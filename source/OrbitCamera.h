#pragma once

// Orbit angles in degrees. The up direction is a signed axis index so
// captures with a different world frame can be viewed without editing PLY.
struct OrbitCamera
{
	double yaw = 20, pitch = 12, zoom = 1;
	int up = 2;

	const char* UpName() const
	{
		switch (up)
		{
		case 1: return "+X";
		case -1: return "-X";
		case 2: return "+Y";
		case -2: return "-Y";
		case 3: return "+Z";
		case -3: return "-Z";
		default: return "?";
		}
	}

	void CycleUp()
	{
		if (up > 0) up = -up;
		else up = up == -3 ? 1 : 1 - up;
	}
};

// Shared by the live editor and the brush benchmark.
inline constexpr OrbitCamera STUDIO_CAMERA{130, 40, 0.95, 3};
inline constexpr OrbitCamera PLANE_CAMERA{143, 29, 1.34};
