#pragma once
#include "display/Display.h"

namespace PDEPreview
{
#ifdef PDE_WITH_MINIFB
bool Available();
void Show(Display& source);
#else
inline bool Available() { return false; }
inline void Show(Display&) {}
#endif
} // namespace PDEPreview
