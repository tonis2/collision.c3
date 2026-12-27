<*
 Exact triangle-to-triangle crossing and closest-point distance queries.
*>
module collision;

import std::math;

const float TRIANGLE_CROSSING_EPS @local = 1.0e-7f;

<* Closest points between two triangles and their Euclidean distance (`0` when crossing or touching). *>
struct TriangleGap
{
	float distance;
	Vec3 on_a;
	Vec3 on_b;
}

<*
 Test whether segment `p` -> `q` intersects `triangle` (including endpoints on the face).

 @param p : "Segment start"
 @param q : "Segment end"
 @param triangle : "Triangle vertices"
 @param at : "Optional intersection point output"

 @return "True when the segment intersects the triangle"
*>
fn bool segment_crosses_triangle(Vec3 p, Vec3 q, TriangleVerts triangle, Vec3* at = null)
{
	Vec3 direction = q - p;
	Vec3 edge1 = triangle[1] - triangle[0];
	Vec3 edge2 = triangle[2] - triangle[0];
	Vec3 h = direction.cross(edge2);
	float a = edge1.dot(h);
	float scale = edge1.length_sq() * edge2.length_sq() * direction.length_sq();
	if (a * a <= TRIANGLE_CROSSING_EPS * TRIANGLE_CROSSING_EPS * scale) return false;

	float f = 1.0f / a;
	Vec3 s = p - triangle[0];
	float u = f * s.dot(h);
	if (u < 0.0f || u > 1.0f) return false;

	Vec3 sq = s.cross(edge1);
	float v = f * direction.dot(sq);
	if (v < 0.0f || u + v > 1.0f) return false;

	float t = f * edge2.dot(sq);
	if (t < 0.0f || t > 1.0f) return false;
	if (at) *at = p + direction * t;
	return true;
}

<*
 Test whether any edge of either triangle crosses the face of the other.

 @param a : "First triangle"
 @param b : "Second triangle"
 @param at : "Optional first crossing point output"

 @return "True when an edge-face crossing exists"
*>
fn bool triangles_cross(TriangleVerts a, TriangleVerts b, Vec3* at = null)
{
	for (usz i = 0; i < 3; i++)
	{
		usz next = (i + 1) % 3;
		if (segment_crosses_triangle(a[i], a[next], b, at)) return true;
		if (segment_crosses_triangle(b[i], b[next], a, at)) return true;
	}
	return false;
}

<*
 Compute the closest points and distance between two triangles (`0` when crossing or overlapping).

 @param a : "First triangle"
 @param b : "Second triangle"

 @return "`TriangleGap` with distance and witness points on both triangles"
*>
fn TriangleGap triangle_gap(TriangleVerts a, TriangleVerts b)
{
	Vec3 crossing;
	if (triangles_cross(a, b, &crossing)) return { .distance = 0.0f, .on_a = crossing, .on_b = crossing };

	TriangleGap gap = { .distance = float::max };
	for (usz i = 0; i < 3; i++)
	{
		Vec3 on_b = b.closest_point(a[i]);
		float to_b = (a[i] - on_b).length_sq();
		if (to_b < gap.distance) gap = { .distance = to_b, .on_a = a[i], .on_b = on_b };
		Vec3 on_a = a.closest_point(b[i]);
		float to_a = (b[i] - on_a).length_sq();
		if (to_a < gap.distance) gap = { .distance = to_a, .on_a = on_a, .on_b = b[i] };
	}
	for (usz i = 0; i < 3; i++)
	{
		usz i_next = (i + 1) % 3;
		for (usz j = 0; j < 3; j++)
		{
			usz j_next = (j + 1) % 3;
			Vec3 on_a;
			Vec3 on_b;
			closest_points_segments(a[i], a[i_next], b[j], b[j_next], &on_a, &on_b);
			float between = (on_a - on_b).length_sq();
			if (between < gap.distance) gap = { .distance = between, .on_a = on_a, .on_b = on_b };
		}
	}
	gap.distance = math::sqrt(gap.distance);
	return gap;
}

<*
 Return the minimum Euclidean distance between two triangles (`0` when crossing or touching).

 @param a : "First triangle"
 @param b : "Second triangle"

 @return "Non-negative Euclidean distance"
*>
fn float triangle_distance(TriangleVerts a, TriangleVerts b) => triangle_gap(a, b).distance;

fn bool corners_beyond_plane(TriangleVerts a, TriangleVerts b, float clearance) @local
{
	Vec3 normal = (a[1] - a[0]).cross(a[2] - a[0]);
	float length = normal.length();
	if (length <= 0.0f) return false;
	normal = normal / length;
	float d0 = (b[0] - a[0]).dot(normal);
	float d1 = (b[1] - a[0]).dot(normal);
	float d2 = (b[2] - a[0]).dot(normal);
	if (d0 > clearance && d1 > clearance && d2 > clearance) return true;
	return d0 < -clearance && d1 < -clearance && d2 < -clearance;
}

<*
 Conservative separating-plane rejection: returns true only when every vertex of one
 triangle lies strictly beyond `clearance` on the same side of the other's plane.

 @param a : "First triangle"
 @param b : "Second triangle"
 @param clearance : "Distance threshold"

 @return "True when the triangles are provably further apart than `clearance`"
*>
fn bool triangles_apart_by_plane(TriangleVerts a, TriangleVerts b, float clearance)
{
	return corners_beyond_plane(a, b, clearance) || corners_beyond_plane(b, a, clearance);
}
