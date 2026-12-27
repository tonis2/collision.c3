<*
 Pairing of a solid `VoxelGrid` with per-vertex interior cell anchors for one mesh.
*>
module collision;

import std::math;

// Ensure `collision::Triangle` stays layout-identical to three packed uint indices.
$assert Triangle::size == uint::size * 3 : "collision::Triangle is no longer three packed uints";

<* Minimum typical shell width in cells before `fitted_voxel_resolution` doubles the grid. *>
const float VOXEL_PIECE_CELLS = 8.0f;

<* Solid voxel grid paired with each mesh vertex's nearest interior cell index (`-1` if unanchored). *>
struct MeshVoxels
{
	VoxelGrid grid;
	int[] anchors; // length == positions.len (owned)
}

<* Return true when the grid contains interior voxels and vertex anchors exist. *>
fn bool MeshVoxels.usable(self) => self.grid.usable() && self.anchors.len > 0;

<*
 Choose `DEFAULT_VOXEL_RESOLUTION`, or double it when more than half of the vertices
 belong to shells narrower than `VOXEL_PIECE_CELLS` cells.

 @param [&inout] allocator : "Scratch allocator for per-shell bounds"
 @param [in] positions : "Vertex positions"
 @param pieces : "Optional shell decomposition of the same mesh"

 @return "Recommended voxel grid resolution along the longest axis"
*>
fn uint fitted_voxel_resolution(Allocator allocator, Vec3[] positions, MeshShells* pieces)
{
	if (pieces == null || !pieces.split()) return DEFAULT_VOXEL_RESOLUTION;
	if (pieces.of.len != positions.len || positions.len == 0) return DEFAULT_VOXEL_RESOLUTION;

	Vec3 min_p = positions[0];
	Vec3 max_p = positions[0];
	foreach (p : positions[1..])
	{
		min_p = { math::min(min_p.x, p.x), math::min(min_p.y, p.y), math::min(min_p.z, p.z) };
		max_p = { math::max(max_p.x, p.x), math::max(max_p.y, p.y), math::max(max_p.z, p.z) };
	}
	Vec3 extent = max_p - min_p;
	float longest = extent.max();
	if (!(longest > 0.0f)) return DEFAULT_VOXEL_RESOLUTION;

	Vec3[] low = alloc::new_array(allocator, Vec3, (sz)pieces.count);
	Vec3[] high = alloc::new_array(allocator, Vec3, (sz)pieces.count);
	defer
	{
		alloc::free(allocator, low);
		alloc::free(allocator, high);
	}
	foreach (&box : low) *box = { 1.0e30f, 1.0e30f, 1.0e30f };
	foreach (&box : high) *box = { -1.0e30f, -1.0e30f, -1.0e30f };

	foreach (usz v, id : pieces.of)
	{
		if (id < 0 || (usz)id >= pieces.count) continue;
		Vec3 at = positions[v];
		low[id] = { math::min(low[id].x, at.x), math::min(low[id].y, at.y), math::min(low[id].z, at.z) };
		high[id] = { math::max(high[id].x, at.x), math::max(high[id].y, at.y), math::max(high[id].z, at.z) };
	}

	float cell = longest / (float)DEFAULT_VOXEL_RESOLUTION;
	usz cramped = 0;
	foreach (id : pieces.of)
	{
		if (id < 0 || (usz)id >= pieces.count) continue;
		Vec3 size = high[id] - low[id];
		if (size.max() < VOXEL_PIECE_CELLS * cell) cramped++;
	}

	return cramped * 2 > positions.len ? DEFAULT_VOXEL_RESOLUTION * 2 : DEFAULT_VOXEL_RESOLUTION;
}

<*
 Voxelize a triangle mesh and record each vertex's nearest interior cell anchor.

 @param [&inout] allocator : "Owns `anchors` array"
 @param [in] positions : "Vertex positions"
 @param [in] indices : "Flat triangle index buffer"
 @param resolution : "Cells along the longest axis (`0` selects `fitted_voxel_resolution`)"
 @param bvh : "Optional prebuilt BVH over the same geometry (borrowed)"
 @param pieces : "Optional shell map used only when `resolution == 0`"

 @return "Owned `MeshVoxels`; free with `MeshVoxels.free`"
*>
fn MeshVoxels build_mesh_voxels(
	Allocator allocator,
	Vec3[] positions,
	uint[] indices,
	uint resolution = 0,
	TriBVH* bvh = null,
	MeshShells* pieces = null)
{
	usz tri_count = indices.len / 3;
	if (positions.len == 0 || tri_count == 0) return {};

	if (resolution == 0) resolution = fitted_voxel_resolution(allocator, positions, pieces);

	Triangle[] triangles = ((Triangle*)indices.ptr)[:tri_count];
	VoxelGrid grid = create_voxel_grid(positions, triangles, resolution, bvh);
	if (!grid.usable()) return {};

	// Scale anchor search radius in model space so refining the grid keeps thin tips anchored.
	int reach = (int)math::max((float)VOXEL_PAD, math::round((float)resolution / 24.0f));
	int[] anchors = alloc::new_array(allocator, int, (sz)positions.len);
	foreach (usz i, position : positions)
	{
		anchors[i] = grid.nearest_cell(position, reach);
	}

	return { .grid = grid, .anchors = anchors };
}

<*
 Release the voxel grid and anchor array owned by `self`.

 @param [&inout] self : "Mesh voxels to free"
 @param [&inout] allocator : "Allocator passed to `build_mesh_voxels`"
*>
fn void MeshVoxels.free(&self, Allocator allocator)
{
	self.grid.free();
	if (self.anchors.len > 0) alloc::free(allocator, self.anchors);
	*self = {};
}
