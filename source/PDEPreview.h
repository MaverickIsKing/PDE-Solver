#pragma once
#include "display/Display.h"

namespace PDEPreview
{
#ifdef PDE_WITH_MINIFB
bool Available();
void Show(Display::Source source);
#else
inline bool Available() { return false; }
inline void Show(Display::Source) {}
#endif
} // namespace PDEPreview
