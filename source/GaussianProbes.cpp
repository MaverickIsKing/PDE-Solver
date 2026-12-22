#include "GaussianGraph.h"
#include "PDESampler.h"
#include "PDEThreads.h"
#include <array>
#include <limits>
#include <stdexcept>

namespace
{
using Node = GaussianGraph::Node;
constexpr uint32_t NONE = std::numeric_limits<uint32_t>::max();
constexpr size_t WIDTH = 8;

// A fixed connected set of splats plays the role of a spherical probe.
// A gate is a vertex with an edge leaving that set.
struct Probe
{
	std::vector<uint32_t> nodes, gates;
};

struct Row
{
	uint32_t probe = NONE;
	double outside = 0, stop = 0;
	std::array<double, WIDTH> green{};
};

// Invert the tiny symmetric positive definite principal block by Cholesky.
// Its diagonal includes edges that leave the probe, just as for a Dirichlet solve.
void Factor(const Probe& b, const std::vector<Node>& nodes, double rate, std::vector<Row>& rows)
{
	const size_t n = b.nodes.size();
	double lower[WIDTH][WIDTH]{};
	for (size_t i = 0; i < n; ++i)
	{
		const auto& node = nodes[b.nodes[i]];
		lower[i][i] = node.mass + rate * node.degree;
		for (const auto& e : node.edges)
			for (size_t j = 0; j < i; ++j)
				if (e.to == b.nodes[j])
					lower[i][j] = -rate * e.weight;
		for (size_t j = 0; j <= i; ++j)
		{
			double x = lower[i][j];
			for (size_t k = 0; k < j; ++k)
				x -= lower[i][k] * lower[j][k];
			if (i == j && !(x > 0 && std::isfinite(x)))
				throw std::runtime_error("Ill-conditioned probe. Reduce the time step or check splat masses.");
			lower[i][j] = i == j ? std::sqrt(x) : x / lower[j][j];
		}
	}
	for (size_t i = 0; i < n; ++i)
	{
		auto& row = rows[b.nodes[i]];
		auto& g = row.green;
		for (size_t j = 0; j < n; ++j)
		{
			double x = double(i == j);
			for (size_t k = 0; k < j; ++k)
				x -= lower[j][k] * g[k];
			g[j] = x / lower[j][j];
		}
		for (size_t j = n; j-- > 0;)
		{
			for (size_t k = j + 1; k < n; ++k)
				g[j] -= lower[k][j] * g[k];
			g[j] /= lower[j][j];
			row.stop += g[j] * nodes[b.nodes[j]].mass;
		}
		if (!(row.stop > 0 && row.stop <= 1 + 1e-8))
			throw std::runtime_error("Invalid probe stopping probability.");
	}
}

std::vector<Probe> Place(const std::vector<Node>& nodes, double rate, size_t walks, std::vector<Row>& rows)
{
	std::vector<Probe> probes;
	for (uint32_t i = 0; i < nodes.size(); ++i)
	{
		if (rows[i].probe != NONE)
			continue;
		const auto id = uint32_t(probes.size());
		auto& b = probes.emplace_back();
		b.nodes.push_back(i);
		rows[i].probe = id;
		// Grow across strong edges. Leave at least one launch per gate.
		while (b.nodes.size() < std::min(walks, WIDTH))
		{
			GaussianGraph::Edge best{NONE, 0};
			for (auto j : b.nodes)
				for (const auto& e : nodes[j].edges)
					if (rows[e.to].probe == NONE && e.weight > best.weight)
						best = e;
			if (best.to == NONE)
				break;
			b.nodes.push_back(best.to);
			rows[best.to].probe = id;
		}
		for (uint32_t j : b.nodes)
		{
			for (const auto& e : nodes[j].edges)
				if (rows[e.to].probe != id)
					rows[j].outside += e.weight;
			if (rows[j].outside > 0)
				b.gates.push_back(j);
		}
		Factor(b, nodes, rate, rows);
	}
	return probes;
}

struct Path
{
	uint32_t launch, reuse, terminal;
};

// An exit through vertex j picks its outside neighbor proportional to W_jk,
// independently of where the path first entered this probe.
Path Trace(uint32_t launch, const std::vector<Node>& nodes, const std::vector<Row>& rows,
           const std::vector<Probe>& probes, double rate, PDESampler& rng)
{
	uint32_t gate = launch, reuse = NONE;
	for (int step = 0; step < 100000; ++step)
	{
		double remaining = rng.Random01() * rows[gate].outside;
		uint32_t i = NONE;
		for (const auto& e : nodes[gate].edges)
			if (rows[e.to].probe != rows[gate].probe)
			{
				i = e.to;
				remaining -= e.weight;
				if (remaining <= 0)
					break;
			}
		const auto& row = rows[i];
		// Stop in this probe, or exit through j with probability
		// G_ij * rate * outside_j. Integrate the terminal value locally.
		double r = rng.Random01() - row.stop;
		if (r <= 0)
			return {launch, reuse, i};
		const auto& b = probes[row.probe];
		if (b.gates.empty())
			return {launch, reuse, i};
		gate = b.gates.back();
		for (size_t j = 0; j < b.nodes.size(); ++j)
		{
			const auto k = b.nodes[j];
			r -= row.green[j] * rate * rows[k].outside;
			if (r <= 0 && rows[k].outside > 0)
			{
				gate = k;
				break;
			}
		}
		// Only reuse the first intermediate exit. This decision precedes
		// sampling its continuation, and its probe differs from the launch.
		if (step == 0)
			reuse = gate;
	}
	throw std::runtime_error("Graph walk exceeded its step limit. Reduce diffusivity or the time step.");
}

template <typename T>
struct Sum
{
	T sum = T(0);
	uint64_t count = 0;
	void Add(const T& value) { sum += value; ++count; }
	T Mean() const { return sum / double(count); }
};

// This system depends only on the graph and the implicit time step.
// Reuse its factorization across frames. The sampled path is independent
// of the right-hand side, so one trace also carries an entire RGB vector.
class GraphProbes
{
	const std::vector<Node>& mNodes;
	double mRate;
	unsigned mWorkers;
	size_t mWalks;
	PDESampler mSeeder;
	std::vector<Row> mRows;
	std::vector<Probe> mProbes;
	std::vector<uint32_t> mOpen;

public:
	GraphProbes(const std::vector<Node>& nodes, double rate, const PDESolver::Options& sampling, unsigned workers)
	    : mNodes(nodes), mRate(rate), mWorkers(workers), mWalks(sampling.walks), mSeeder(sampling.seed), mRows(nodes.size())
	{
		if (sampling.method != PDESolver::WALK_ON_PROBES || sampling.walks < 1 || !workers ||
		    !(rate > 0 && std::isfinite(rate)))
			throw std::invalid_argument("Invalid graph WoP settings or diffusion step.");
		mProbes = Place(nodes, rate, mWalks, mRows);
		for (uint32_t i = 0; i < mProbes.size(); ++i)
			if (!mProbes[i].gates.empty())
				mOpen.push_back(i);
	}

	size_t Count() const { return mProbes.size(); }
	uint64_t Launches() const { return uint64_t(mOpen.size()) * mWalks; }

	template <typename T>
	std::vector<T> Step(const std::vector<T>& previous, uint64_t& reused, std::vector<T>* starts = nullptr)
	{
		const size_t n = mNodes.size();
		std::vector<T> local(n, T(0));
		std::vector<T> startsLocal(starts ? n : 0, T(0));
		// G M applied to the old field inside each probe. For a path
		// ending here this is divided by its local stopping probability.
		for (size_t i = 0; i < n; ++i)
		{
			const auto& b = mProbes[mRows[i].probe];
			for (size_t j = 0; j < b.nodes.size(); ++j)
			{
				const auto k = b.nodes[j];
				const double weight = mRows[i].green[j] * mNodes[k].mass;
				local[i] += weight * previous[k];
				if (starts) startsLocal[i] += weight * (*starts)[k];
			}
		}

		std::vector<Sum<T>> all(n), launchOnly(starts ? n : 0);
		constexpr size_t BATCH = 131072, GROUP = 32;
		const uint64_t launches = Launches();
		std::vector<Path> paths(std::min<uint64_t>(BATCH, launches));
		for (uint64_t first = 0; first < launches; first += BATCH)
		{
			const size_t count = std::min<uint64_t>(BATCH, launches - first);
			// Seed fixed groups, independent of how CPU threads claim them.
			std::vector<uint64_t> seeds((count + GROUP - 1) / GROUP);
			for (auto& seed : seeds) seed = mSeeder.NextSeed();
			PDEThreads::Run(seeds.size(), mWorkers, [&](size_t g) {
				PDESampler rng(seeds[g]);
				for (size_t i = g * GROUP; i < std::min(count, (g + 1) * GROUP); ++i)
				{
					const auto& b = mProbes[mOpen[(first + i) / mWalks]];
					const auto gate = b.gates[((first + i) % mWalks) % b.gates.size()];
					paths[i] = Trace(gate, mNodes, mRows, mProbes, mRate, rng);
				}
			});
			// Accumulate in launch order, independent of worker scheduling.
			for (size_t i = 0; i < count; ++i)
			{
				const auto& path = paths[i];
				const auto k = path.terminal;
				const T value = local[k] / mRows[k].stop;
				if (starts) launchOnly[path.launch].Add(startsLocal[k] / mRows[k].stop);
				all[path.launch].Add(value);
				if (path.reuse != NONE)
				{
					all[path.reuse].Add(value);
					++reused;
				}
			}
		}
		// Every node in a probe shares the same exit means. For heat,
		// advance a separate launch-only history as a reuse diagnostic.
		for (size_t i = 0; i < n; ++i)
		{
			const auto& b = mProbes[mRows[i].probe];
			for (size_t j = 0; j < b.nodes.size(); ++j)
			{
				const auto k = b.nodes[j];
				if (mRows[k].outside == 0)
					continue;
				const double weight = mRows[i].green[j] * mRate * mRows[k].outside;
				local[i] += weight * all[k].Mean();
				if (starts) startsLocal[i] += weight * launchOnly[k].Mean();
			}
		}
		if (starts) *starts = std::move(startsLocal);
		return local;
	}
};

double Average(const std::vector<Node>& nodes, const std::vector<double>& u)
{
	double mass = 0, sum = 0;
	for (size_t i = 0; i < nodes.size(); ++i)
	{
		mass += nodes[i].mass;
		sum += nodes[i].mass * u[i];
	}
	return sum / mass;
}

double Error(const std::vector<Node>& nodes, const std::vector<double>& u, const std::vector<double>& ref)
{
	double mass = 0, sum = 0;
	for (size_t i = 0; i < nodes.size(); ++i)
	{
		const double d = u[i] - ref[i];
		mass += nodes[i].mass;
		sum += nodes[i].mass * d * d;
	}
	return std::sqrt(sum / mass);
}
} // namespace

GaussianGraph::RGBStep GaussianGraph::SolveRGB(const std::vector<Vector3d>& observed, double rate,
                                                const PDESolver::Options& sampling, unsigned workers) const
{
	if (observed.size() != mNodes.size() || !std::all_of(observed.begin(), observed.end(),
	    [](const Vector3d& rgb) { return std::isfinite(glm::length(rgb)); }))
		throw std::invalid_argument("Expected one finite RGB value per graph node.");
	GraphProbes probes(mNodes, rate, sampling, workers);
	RGBStep result;
	result.probes = probes.Count();
	result.paths = probes.Launches();
	result.estimate = probes.Step(observed, result.reused);
	return result;
}

GaussianField GaussianGraph::SolveHeat(const std::vector<double>& initial, const PDESolver::HeatOptions& options,
                                       bool keepFrames) const
{
	const size_t n = mNodes.size();
	if (options.frames < 2 || options.frames > 241 || !(options.duration > 0 && options.diffusivity > 0) ||
	    initial.size() != n || !std::all_of(initial.begin(), initial.end(), [](double v) { return std::isfinite(v); }))
		throw std::invalid_argument("Invalid graph heat settings or initial field.");
	const double rate = options.duration * options.diffusivity / (options.frames - 1);
	GraphProbes probes(mNodes, rate, options.sampling, options.workers);
	GaussianField field;
	field.probes = probes.Count();
	for (const auto& node : mNodes)
	{
		field.active.push_back(node.splat);
		field.edges += node.edges.size();
	}
	field.edges /= 2;
	field.frames.reserve(keepFrames ? options.frames : 1);
	field.frames.push_back({initial, initial, 0, 0});
	const double initialHeat = Average(mNodes, initial);
	std::vector<double> starts(initial);
	for (int f = 1; f < options.frames; ++f)
	{
		const auto& last = field.frames.back();
		GaussianField::Frame frame;
		frame.time = options.duration * (double(f) / (options.frames - 1));
		frame.reference = ImplicitStep(last.reference, rate);
		frame.estimate = probes.Step(last.estimate, field.reused, &starts);
		field.paths += probes.Launches();
		for (size_t i = 0; i < n; ++i)
			field.maxError = std::max(field.maxError, std::abs(frame.estimate[i] - frame.reference[i]));
		frame.rmse = Error(mNodes, frame.estimate, frame.reference);
		// Scripts need the final image and overall error scale. Avoid
		// retaining two full fields per frame without a playback window.
		if (keepFrames) field.frames.push_back(std::move(frame));
		else field.frames.back() = std::move(frame);
	}
	const auto& end = field.frames.back();
	field.startsRMSE = Error(mNodes, starts, end.reference);
	field.startsOnly = std::move(starts);
	field.heatDrift = Average(mNodes, end.estimate) - initialHeat;
	field.referenceDrift = Average(mNodes, end.reference) - initialHeat;
	return field;
}
