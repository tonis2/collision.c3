<*
 Tests for pure mesh topology, voxel anchors, triangle distance, segment distance, and basis quaternion helpers.
*>
module collision_tests::mesh_topology;

import collision;
import collision_testutil;
import std::collections::list;
import std::core::test;
import std::math;

alias Vec2 = float[<2>];
alias Vec3 = float[<3>];
alias PointList = List {Vec3};
alias TriList = List {Triangle};
alias IndexList = List {uint};

fn void append_flat_indices(IndexList* dst, TriList* src)
{
	foreach (tri : *src)
	{
		dst.push(tri.x);
		dst.push(tri.y);
		dst.push(tri.z);
	}
}

fn void test_segment_distance_sq() @test
{
	test::@check(math::abs(collision::segment_distance_sq({ 0.5f, 2.0f, 0.0f }, { 0, 0, 0 }, { 1, 0, 0 }) - 4.0f) < 1e-5f);
	test::@check(math::abs(collision::segment_distance_sq({ -1.0f, 0.0f, 0.0f }, { 0, 0, 0 }, { 1, 0, 0 }) - 1.0f) < 1e-5f);
	test::@check(math::abs(collision::segment_distance_sq({ 3.0f, 4.0f, 0.0f }, { 0, 0, 0 }, { 0, 0, 0 }) - 25.0f) < 1e-5f);
}

fn void test_quat_from_basis_and_matrix_including_half_turn() @test
{
	Quaternionf id = collision::quat_from_basis({ 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }).normalize();
	Vec3 v = id.rotate_vec3({ 1, 2, 3 });
	test::@check(v.near({ 1, 2, 3 }, 1e-5f));

	// 180° around Y: exercises the non-positive-trace Shepperd branch.
	Quaternionf half_y = collision::quat_from_basis({ -1, 0, 0 }, { 0, 1, 0 }, { 0, 0, -1 }).normalize();
	test::@check(half_y.rotate_vec3({ 1, 2, 3 }).near({ -1, 2, -3 }, 1e-5f));

	Matrix4f m = half_y.to_matrix();
	Quaternionf back = collision::quat_from_matrix(m);
	test::@check(back.rotate_vec3({ 1, 2, 3 }).near({ -1, 2, -3 }, 1e-5f));

	Quaternionf half_x = collision::quat_from_basis({ 1, 0, 0 }, { 0, -1, 0 }, { 0, 0, -1 }).normalize();
	test::@check(half_x.rotate_vec3({ 1, 2, 3 }).near({ 1, -2, -3 }, 1e-5f));

	Quaternionf half_z = collision::quat_from_basis({ -1, 0, 0 }, { 0, -1, 0 }, { 0, 0, 1 }).normalize();
	test::@check(half_z.rotate_vec3({ 1, 2, 3 }).near({ -1, -2, 3 }, 1e-5f));
}

fn void test_shells_and_uv_islands() @test
{
	PointList verts;
	TriList tris;
	IndexList indices;
	verts.init(mem);
	tris.init(mem);
	indices.init(mem);
	defer
	{
		verts.free();
		tris.free();
		indices.free();
	}

	collision_testutil::push_box(&verts, &tris, { -1, -1, -1 }, { -0.2, 1, 1 });
	collision_testutil::push_box(&verts, &tris, { 0.2, -1, -1 }, { 1, 1, 1 });
	append_flat_indices(&indices, &tris);

	collision::MeshShells shells = collision::build_shells(mem, verts.array_view(), indices.array_view());
	defer shells.free(mem);
	test::@check(shells.split());
	test::@check(shells.count == 2);
	test::@check(shells.size(0) == 8);
	test::@check(shells.size(1) == 8);

	// Duplicate vertex with distinct UV on a single quad splits into 2 UV islands while staying 1 shell.
	Vec3[6] qpos = {
		{ 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 },
		{ 1, 0, 0 }, { 2, 0, 0 }, { 2, 1, 0 },
	};
	uint[6] qidx = { 0, 1, 2, 3, 4, 5 };
	Vec2[6] quv_same = {
		{ 0, 0 }, { 0.5, 0 }, { 0.5, 1 },
		{ 0.5, 0 }, { 1, 0 }, { 1, 1 },
	};
	Vec2[6] quv_split = {
		{ 0, 0 }, { 0.4, 0 }, { 0.4, 1 },
		{ 0.6, 0 }, { 1, 0 }, { 1, 1 },
	};

	collision::MeshShells one_shell = collision::build_shells(mem, qpos[..], qidx[..]);
	defer one_shell.free(mem);
	test::@check(one_shell.count == 1);

	collision::MeshShells same_uv = collision::build_uv_islands(mem, qpos[..], qidx[..], quv_same[..]);
	defer same_uv.free(mem);
	test::@check(same_uv.count == 1);

	collision::MeshShells split_uv = collision::build_uv_islands(mem, qpos[..], qidx[..], quv_split[..]);
	defer split_uv.free(mem);
	test::@check(split_uv.count == 2);
}

fn void test_adjacency_joined_layers_and_mirror() @test
{
	// Two parallel quads separated by 0.05 in Z: spatial gap < 0.1, disconnected along surface.
	Vec3[6] pos = {
		{ -1, 0, 0 }, { 0, 0, 0 }, { 1, 0, 0 },
		{ -1, 0, 0.05 }, { 0, 0, 0.05 }, { 1, 0, 0.05 },
	};
	uint[6] idx = { 0, 1, 2, 3, 4, 5 };

	collision::MeshAdjacency adj = collision::build_adjacency(mem, pos[..], idx[..]);
	defer adj.free(mem);
	test::@check(adj.usable());
	test::@check(adj.classes() == 6);
	test::@check(adj.around(adj.class_of[0]).len == 2);

	collision::JoinedLayers layers = collision::build_joined_layers(mem, pos[..], &adj, 0.1f, 3.0f);
	defer layers.free(mem);
	test::@check(layers.around(adj.class_of[0]).len == 1);
	test::@check(layers.around(adj.class_of[0])[0] == adj.class_of[3]);

	collision::MirrorLookup mirror = collision::build_mirror_lookup(mem, pos[..], { 0, 0, 0 }, { 1, 0, 0 }, 0.01f);
	defer mirror.free(mem);
	test::@check(mirror.twin_of(pos[0]) == 2);
	test::@check(mirror.twin_of(pos[1]) == 1);
	test::@check(mirror.twin_of({ 5, 5, 5 }) == -1);
}

fn void test_mesh_voxels_and_fitted_resolution() @test
{
	PointList verts;
	TriList tris;
	IndexList indices;
	verts.init(mem);
	tris.init(mem);
	indices.init(mem);
	defer
	{
		verts.free();
		tris.free();
		indices.free();
	}

	collision_testutil::push_box(&verts, &tris, { -0.5, -0.25, -0.25 }, { 0.5, 0.25, 0.25 });
	append_flat_indices(&indices, &tris);

	collision::MeshShells shells = collision::build_shells(mem, verts.array_view(), indices.array_view());
	defer shells.free(mem);
	test::@check(collision::fitted_voxel_resolution(mem, verts.array_view(), &shells) == collision::DEFAULT_VOXEL_RESOLUTION);

	collision::MeshVoxels voxels = collision::build_mesh_voxels(mem, verts.array_view(), indices.array_view(), 24, null, &shells);
	defer voxels.free(mem);
	test::@check(voxels.usable());
	test::@check(voxels.anchors.len == verts.len());
	foreach (anchor : voxels.anchors) test::@check(anchor >= 0);
}

fn void test_triangle_distance_and_crossing() @test
{
	collision::TriangleVerts a = { { 0, 0, 0 }, { 2, 0, 0 }, { 0, 2, 0 } };
	collision::TriangleVerts b = { { 0, 0, 1 }, { 2, 0, 1 }, { 0, 2, 1 } };
	collision::TriangleVerts cross = { { 0.5f, 0.5f, -1 }, { 0.5f, 0.5f, 1 }, { 1.5f, 0.5f, 0 } };

	test::@check(!collision::triangles_cross(a, b));
	test::@check(collision::triangles_apart_by_plane(a, b, 0.5f));
	test::@check(!collision::triangles_apart_by_plane(a, b, 1.5f));
	collision::TriangleGap gap = collision::triangle_gap(a, b);
	test::@check(math::abs(gap.distance - 1.0f) < 1e-5f);
	test::@check(math::abs(collision::triangle_distance(a, b) - 1.0f) < 1e-5f);

	Vec3 hit;
	test::@check(collision::triangles_cross(a, cross, &hit));
	test::@check(math::abs(hit.z) < 1e-5f);
	test::@check(collision::triangle_distance(a, cross) == 0.0f);
}
