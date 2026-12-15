#include "Material.h"

Color LambertMaterial::BRDF(Vector2f uv, const Vector3f& wo, const Vector3f& wi) const
{
	if (wo.z <= 0 || wi.z <= 0) { return Color(0.0f); }
	Vector3f albedo = mAlbedo;
	if (m_pAlbedoMap)
	{
		albedo *= m_pAlbedoMap->Sample<Color>(uv);
	}
	return albedo * INV_PI;
}

Vector3f LambertMaterial::SampleWi(Vector2f uv, const Vector3f& wo, float& pdf) const
{
	float e1 = Random01();
	float e2 = Random01();

	float cosTheta = sqrt(1.0f - e1);
	float sinTheta = sqrt(e1);
	float phi = 2.0f * PI * e2;
	Vector3f wi = Vector3f(sinTheta * cos(phi), sinTheta * sin(phi), cosTheta);
	pdf = cosTheta * INV_PI;
	return wi;
}


Color ConductorSpecularMaterial::BRDF(Vector2f uv, const Vector3f& wo, const Vector3f& wi) const
{
	if (!(fabs(wo.x + wi.x) < 1e-4f && fabs(wo.y + wi.y) < 1e-4f && fabs(wo.z - wi.z) < 1e-4f))
	{
		return Color(0.0f, 0.0f, 0.0f);
	}
	float cosTheta = std::max(1e-5f, wi.z);
	Color k = mAbsorptionCoef;
	// r parallel
	Color r1 = ((mEta * mEta + k * k) * cosTheta * cosTheta - 2.0f * mEta * cosTheta + 1.0f) / ((mEta * mEta + k * k) * cosTheta * cosTheta + 2.0f * mEta * cosTheta + 1.0f);
	// r perp
	Color r2 = (mEta * mEta + k * k - 2.0f * mEta * cosTheta + cosTheta * cosTheta) / (mEta * mEta + k * k + 2.0f * mEta * cosTheta + cosTheta * cosTheta);
	// fresnel
	Color Fr = (r1 + r2) * 0.5f;
	return Fr * mReflectionColor / std::max(fabs(cosTheta), 1e-5f);
}

Vector3f ConductorSpecularMaterial::SampleWi(Vector2f uv, const Vector3f& wo, float& pdf) const
{
	Vector3f wi(-wo.x, -wo.y, wo.z);
	pdf = 1.0f;
	return wi;
}

Color DielectricSpecularMaterial::BRDF(Vector2f uv, const Vector3f& wo, const Vector3f& wi) const
{
	float cos_i = fabs(wi.z);
	float eta_i, eta_t;
	if (wi.z > 0)
	{
		eta_i = 1.0f;
		eta_t = mEta;
	}
	else
	{
		eta_t = 1.0f;
		eta_i = mEta;
	}
	Vector3f wt;

	float Fr = 1.0f;
	if (ComputeRefractVector(wi, eta_i, eta_t, wt))
	{
		float cos_t = fabs(wt.z);
		Fr = Fresnel(eta_i, eta_t, cos_i, cos_t);
	}
	return Color(Fr) / std::max(cos_i, 1e-3f);
}

Color DielectricSpecularMaterial::BTDF(const Vector3f& wo, const Vector3f& wi) const
{
	float cos_i = fabs(wi.z);
	float eta_i, eta_t;
	if (wi.z > 0)
	{
		eta_i = 1.0f;
		eta_t = mEta;
	}
	else
	{
		eta_t = 1.0f;
		eta_i = mEta;
	}
	float cos_t = fabs(wo.z);
	float Fr = Fresnel(eta_i, eta_t, cos_i, cos_t);
	return mTransmissionColor * glm::max(0.0f, 1.0f - Fr) * (eta_i * eta_i) / (eta_t * eta_t * std::max(cos_i, 1e-3f));
}

bool DielectricSpecularMaterial::SampleWt(const Vector3f& wi, Vector3f& wt) const
{
	float cos_i = std::fabs(wi.z);
	float eta_i, eta_t;
	if (wi.z > 0)
	{
		eta_i = 1.0f;
		eta_t = mEta;
	}
	else
	{
		eta_t = 1.0f;
		eta_i = mEta;
	}
	return ComputeRefractVector(wi, eta_i, eta_t, wt);
}

Vector3f DielectricSpecularMaterial::SampleWi(Vector2f uv, const Vector3f& wo, float& pdf) const
{
	Vector3f wi(-wo.x, -wo.y, wo.z);
	pdf = 1.0f;
	return wi;
}

float DielectricSpecularMaterial::Fresnel(float eta_i, float eta_t, float cos_i, float cos_t)
{
	float r1 = (eta_t * cos_i - eta_i * cos_t) / (eta_t * cos_i + eta_i * cos_t);
	float r2 = (eta_i * cos_i - eta_t * cos_t) / (eta_i * cos_i + eta_t * cos_t);
	return 0.5f * (r1 * r1 + r2 * r2);
}

Color OrenNayarMaterial::BRDF(Vector2f uv, const Vector3f& wo, const Vector3f& wi) const
{
	static const float epsilon = 1e-5f;
	if (wo.z <= epsilon || wi.z <= epsilon) { return Color(0.0f); }
	float sigma2 = mSigma * mSigma;
	float A = 1.0f - (sigma2 / (2.0f * (sigma2 + 0.33f)));
	float B = 0.45f * sigma2 / (sigma2 + 0.09f);

	float cosTheta_i = wi.z;
	float sinTheta_i = std::sqrt(std::max(epsilon, 1.0f - cosTheta_i * cosTheta_i));
	float cosPhi_i = wi.x / std::max(epsilon, sinTheta_i);
	float sinPhi_i = wi.y / std::max(epsilon, sinTheta_i);
	float tanTheta_i = sinTheta_i / std::max(epsilon, cosTheta_i);

	float cosTheta_o = wo.z;
	float sinTheta_o = std::sqrt(std::max(epsilon, 1.0f - cosTheta_o * cosTheta_o));
	float cosPhi_o = wo.x / std::max(epsilon, sinTheta_o);
	float sinPhi_o = wo.y / std::max(epsilon, sinTheta_o);
	float tanTheta_o = sinTheta_o / std::max(epsilon, cosTheta_o);

	float sinAlpha = std::max(sinTheta_i, sinTheta_o);
	float tanBeta = std::min(tanTheta_i, tanTheta_o);

	float cosDeltaPhi = cosPhi_i * cosPhi_o + sinPhi_i * sinPhi_o;

	Vector3f albedo = mAlbedo;

	if (m_pAlbedoMap)
	{
		albedo *= m_pAlbedoMap->Sample<Color>(uv);
	}

	return albedo * INV_PI * (A + B *std::max(0.0f, cosDeltaPhi) * sinAlpha * tanBeta);
}

Vector3f OrenNayarMaterial::SampleWi(Vector2f uv, const Vector3f& wo, float& pdf) const
{// same as lambert sampleWi
	float e1 = Random01();
	float e2 = Random01();

	float cosTheta = sqrt(1.0f - e1);
	float sinTheta = sqrt(e1);
	float phi = 2.0f * PI * e2;
	Vector3f wi;
	wi.x = sinTheta * cos(phi);
	wi.y = sinTheta * sin(phi);
	wi.z = cosTheta;
	pdf = cosTheta * INV_PI;
	return wi;
}

Color TorranceSparrowMaterial::BRDF(Vector2f uv, const Vector3f& wo, const Vector3f& wi) const
{
	static const float epsilon = 1e-5f;
	if (wo.z <= epsilon || wi.z <= epsilon) { return Color(0.0f); }
	Vector3f wh = glm::normalize(wi + wo);
	// BRDF = D * G * Fr / 4 * cos(theta_i) * cos(theta_o)
	// D
	float D = (mExponent + 2.0f) * INV_PI * std::pow(wh.z, mExponent) / 2.0f;
	// G
	float denominator = std::max(epsilon, glm::dot(wo, wh));
	float G = std::min(1.0f, std::min(2 * wh.z * wo.z, 2 * wh.z * wi.z) / denominator);
	// Fr (theta is between wh & wi!)
	float cosTheta = std::max(epsilon, glm::dot(wh, wi));
	Color k = mAbsorptionCoef;
	Color r1 = ((mEta * mEta + k * k) * cosTheta * cosTheta - 2.0f * mEta * cosTheta + 1.0f) / ((mEta * mEta + k * k) * cosTheta * cosTheta + 2.0f * mEta * cosTheta + 1.0f);
	Color r2 = (mEta * mEta + k * k - 2.0f * mEta * cosTheta + cosTheta * cosTheta) / (mEta * mEta + k * k + 2.0f * mEta * cosTheta + cosTheta * cosTheta);
	Color Fr = (r1 + r2) * 0.5f;

	return mReflectionColor * D * G * Fr / (4.0f * wo.z * wi.z);
}

Vector3f TorranceSparrowMaterial::SampleWi(Vector2f uv, const Vector3f& wo, float& pdf) const
{
	float e1 = Random01();
	float e2 = Random01();
	float cosTheta_h = std::pow(e1, 1.0f / (mExponent + 1.0f));
	float sinTheta_h = std::sqrt(std::max(1e-5f, 1 - cosTheta_h * cosTheta_h));
	float phi_h = 2 * PI * e2;
	Vector3f wh = Vector3f(sinTheta_h * cos(phi_h), sinTheta_h * sin(phi_h), cosTheta_h);
	Vector3f wi = 2 * glm::dot(wo, wh) * wh - wo;
	float pdf_wh = (mExponent + 1) * std::pow(cosTheta_h, mExponent) * 0.5f * INV_PI;
	pdf = pdf_wh / std::max(1e-5f, 4.0f * glm::dot(wo, wh));
	return wi;
}

Color CookTorranceMaterial::BRDF(Vector2f uv, const Vector3f& wo, const Vector3f& wi) const
{
	static const float epsilon = 1e-5f;
	if (wo.z <= epsilon || wi.z <= epsilon)
	{
		return Color(0.0f);
	}

	Color albedo = mAlbedo;
	if (m_pAlbedoMap)
	{
		albedo *= m_pAlbedoMap->Sample<Color>(uv);
	}

	float roughness = mRoughness;
	if (m_pRoughnessMap)
	{
		roughness *= m_pRoughnessMap->Sample<float>(uv);
	}

	roughness = glm::clamp(roughness, 0.03f, 1.0f);

	float metallic = mMetallic;
	if (m_pMetallicMap)
	{
		metallic *= m_pMetallicMap->Sample<float>(uv);
	}

	metallic = glm::clamp(metallic, 0.03f, 1.0f);

	Vector3f wh = glm::normalize(wi + wo);
	// D
	float D = DistributionGGX(roughness, wh);

	// F
	Color F = FresnelSchlick(metallic, albedo, wo, wh);

	// G
	float G = GeometrySmith(roughness, wi, wo);

	Color Kd = (Color(1.0f) - F) * (1.0f - metallic);
	return Kd * albedo * INV_PI + F * G * D / (4.0f * wo.z * wi.z);
}

Vector3f CookTorranceMaterial::SampleWi(Vector2f uv, const Vector3f& wo, float& pdf) const
{
	float roughness = mRoughness;
	if (m_pRoughnessMap)
	{
		roughness *= m_pRoughnessMap->Sample<float>(uv);
	}

	roughness = glm::clamp(roughness, 0.03f, 1.0f);

	float metallic = mMetallic;
	if (m_pMetallicMap)
	{
		metallic *= m_pMetallicMap->Sample<float>(uv);
	}

	Vector3f wi;
	float e1 = Random01();
	float e2 = Random01();

	float p1 = 0, p2 = 0;
	roughness = glm::clamp(roughness, 0.03f, 1.0f);
	float weight = metallic;
	if (Random01() < weight)
	{
		float a = roughness * roughness;
		float a2 = a * a;
		float cosTheta_h = std::sqrt(std::max(0.0f, (1.0f - e1) / std::max(1e-5f, e1 * (a2 - 1.0f) + 1.0f)));
		float sinTheta_h = std::sqrt(std::max(1e-5f, 1.0f - cosTheta_h * cosTheta_h));
		float phi_h = e2 * 2.0f * PI;

		Vector3f wh{ Vector3f(sinTheta_h * std::cos(phi_h), sinTheta_h * std::sin(phi_h), cosTheta_h) };

		float woDotWh = glm::dot(wo, wh);
		if (woDotWh <= 0.0f)
		{
			pdf = 0.0f;
			return Vector3f(0.0f, 0.0f, 1.0f);
		}
		wi = 2.0f * woDotWh * wh - wo;
		if (wi.z <= 0)
		{
			pdf = 0.0f;
			return wi;
		}
		// p(wi) = p(wh) / (4 * dot(wo,wh))
		// p(wh) = D(wh) * cos(Theta_h)
		p2 = DistributionGGX(roughness, wh) * cosTheta_h / (4.0f * woDotWh);
		p1 = wi.z * INV_PI;
	}
	else
	{
		float cosTheta = sqrt(1.0f - e1);
		float sinTheta = sqrt(e1);
		float phi = 2.0f * PI * e2;
		wi.x = sinTheta * cos(phi);
		wi.y = sinTheta * sin(phi);
		wi.z = cosTheta;
		Vector3f wh = glm::normalize(wo + wi);
		float woDotWh = glm::dot(wo, wh);
		p1 = cosTheta * INV_PI;
		if (woDotWh > 0 && wh.z > 0)
		{
			p2 = DistributionGGX(roughness, wh) * wh.z / (4.0f * woDotWh);
		}
	}
	pdf = weight * p2 + (1.0f - weight) * p1;
	return wi;
}

// **** formula involved to compute CookTorrance BRDF
Color CookTorranceMaterial::FresnelSchlick(float metallic, const Color& albedo, const Vector3f& wo, const Vector3f& wh)
{
	Color F0 = glm::mix(Color(0.04f), albedo, metallic);
	float cos_wowh = glm::clamp(glm::dot(wo, wh), 0.0f, 1.0f);
	return F0 + (Color(1.0f) - F0) * std::pow(1.0f - cos_wowh, 5.0f);
}

float CookTorranceMaterial::DistributionGGX(float roughness, const Vector3f& wh)
{
	float a = roughness * roughness;
	float a2 = a * a;
	float denom = wh.z * wh.z * (a2 - 1.0f) + 1.0f;
	denom = PI * denom * denom;
	return a2 / std::max(denom, 1e-8f);
}

float CookTorranceMaterial::GeometrySmith(float roughness, const Vector3f& wi, const Vector3f& wo)
{
	float k = (roughness + 1) * (roughness + 1) / 8.0f;
	return GeometrySchlickGGX(k, std::abs(wi.z)) * GeometrySchlickGGX(k, std::abs(wo.z));
}

float CookTorranceMaterial::GeometrySchlickGGX(float k, float NdotV)
{
	// normal dot wo
	float nom = NdotV;
	float denom = NdotV * (1.0f - k) + k;
	return nom / std::max(denom, 1e-5f);
}
// formula involved to compute CookTorrance BRDF ****