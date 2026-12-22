#pragma once
#include <stdexcept>
#include <string>

inline void Check(bool condition, const std::string& message)
{
	if (!condition) throw std::runtime_error(message);
}

template <class Function>
void ExpectError(Function run, const std::string& message)
{
	try { run(); }
	catch (const std::exception&) { return; }
	throw std::runtime_error(message);
}
