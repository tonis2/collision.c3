<*
 Pure triangle-mesh topology helpers: connected shells, UV islands, welded vertex
 adjacency, nearby surface layers, and mirror-plane vertex lookup.

 Coincident positions are welded with exact equality rather than a tolerance because
 UV/normal seams duplicate identical floats, while a tolerance would merge narrow gaps.
*>
module collision;

import std::collections::list;
import std::math;
import std::sort;

struct PlacedVertex @private
{
	Vec3 at;
	usz index;
}

fn int by_position(PlacedVertex a, PlacedVertex b) @private
{
	if (a.at.x != b.at.x) return a.at.x < b.at.x ? -1 : 1;
	if (a.at.y != b.at.y) return a.at.y < b.at.y ? -1 : 1;
	if (a.at.z != b.at.z) return a.at.z < b.at.z ? -1 : 1;
	return 0;
}

fn usz dsu_representative(usz[] parent, usz a) @local
{
	while (parent[a] != a)
	{
		parent[a] = parent[parent[a]];
		a = parent[a];
	}
	return a;
}

fn void dsu_join(usz[] parent, usz[] weight, usz a, usz b) @local
{
	usz ra = dsu_representative(parent, a);
	usz rb = dsu_representative(parent, b);
	if (ra == rb) return;

	if (weight[ra] < weight[rb])
	{
		usz swap = ra;
		ra = rb;
		rb = swap;
	}
	parent[rb] = ra;
	weight[ra] += weight[rb];
}

// Assign shell ids in first-seen vertex order so identical meshes keep stable numbering.
fn MeshShells number_shells(Allocator allocator, usz[] parent) @local
{
	usz count = parent.len;
	int[] of = alloc::new_array(allocator, int, (sz)count);
	of[:count] = -1;

	usz next = 0;
	for (usz i = 0; i < count; i++)
	{
		usz root = dsu_representative(parent, i);
		if (of[root] < 0)
		{
			of[root] = (int)next;
			next++;
		}
		of[i] = of[root];
	}
	return { .of = of, .count = next };
}

<* Connected component id per vertex and total component count. *>
struct MeshShells
{
	int[] of;   // shell id per vertex (owned)
	usz count;  // distinct shell count
}

<* Return true when the mesh has more than one disconnected piece. *>
fn bool MeshShells.split(self) => self.count > 1;

<*
 Count vertices belonging to `shell`.

 @param shell : "Shell id in `[0, self.count)`"

 @return "Number of vertices assigned to `shell`"
*>
fn usz MeshShells.size(self, int shell)
{
	usz total = 0;
	foreach (id : self.of)
	{
		if (id == shell) total++;
	}
	return total;
}

<*
 Release memory owned by `self`.

 @param [&inout] self : "Shell map to free"
 @param [&inout] allocator : "Allocator passed to `build_shells` or `build_uv_islands`"
*>
fn void MeshShells.free(&self, Allocator allocator)
{
	if (self.of.len > 0) alloc::free(allocator, self.of);
	*self = {};
}

<*
 Partition a triangle mesh into connected components, welding exact duplicate positions
 so UV and normal seams do not split closed solids into separate pieces.

 @param [&inout] allocator : "Owns returned arrays"
 @param [in] positions : "Vertex positions"
 @param [in] indices : "Flat triangle index buffer"

 @return "Owned `MeshShells` map; free with `MeshShells.free`"
*>
fn MeshShells build_shells(Allocator allocator, Vec3[] positions, uint[] indices)
{
	usz count = positions.len;
	if (count == 0) return {};

	usz[] parent = alloc::new_array(allocator, usz, (sz)count);
	usz[] weight = alloc::new_array(allocator, usz, (sz)count);
	defer
	{
		alloc::free(allocator, parent);
		alloc::free(allocator, weight);
	}
	for (usz i = 0; i < count; i++)
	{
		parent[i] = i;
		weight[i] = 1;
	}

	for (usz t = 0; t + 2 < indices.len; t += 3)
	{
		usz a = (usz)indices[t];
		usz b = (usz)indices[t + 1];
		usz c = (usz)indices[t + 2];
		if (a >= count || b >= count || c >= count) continue;
		dsu_join(parent, weight, a, b);
		dsu_join(parent, weight, a, c);
	}

	PlacedVertex[] order = alloc::new_array(allocator, PlacedVertex, (sz)count);
	defer alloc::free(allocator, order);
	foreach (usz i, position : positions) order[i] = { .at = position, .index = i };
	sort::quicksort(order, &by_position);

	for (usz i = 1; i < count; i++)
	{
		if (by_position(order[i - 1], order[i]) != 0) continue;
		dsu_join(parent, weight, order[i - 1].index, order[i].index);
	}

	return number_shells(allocator, parent);
}

<*
 Partition a triangle mesh into UV islands, welding coincident vertices only when their
 UV coordinates also match.

 @param [&inout] allocator : "Owns returned arrays"
 @param [in] positions : "Vertex positions"
 @param [in] indices : "Flat triangle index buffer"
 @param [in] uvs : "One UV coordinate per vertex"
 @require uvs.len == positions.len : "UV count must match vertex count"

 @return "Owned `MeshShells` island map; free with `MeshShells.free`"
*>
fn MeshShells build_uv_islands(Allocator allocator, Vec3[] positions, uint[] indices, Vec2[] uvs)
{
	usz count = positions.len;
	if (count == 0) return {};

	usz[] parent = alloc::new_array(allocator, usz, (sz)count);
	usz[] weight = alloc::new_array(allocator, usz, (sz)count);
	defer
	{
		alloc::free(allocator, parent);
		alloc::free(allocator, weight);
	}
	for (usz i = 0; i < count; i++)
	{
		parent[i] = i;
		weight[i] = 1;
	}

	for (usz t = 0; t + 2 < indices.len; t += 3)
	{
		usz a = (usz)indices[t];
		usz b = (usz)indices[t + 1];
		usz c = (usz)indices[t + 2];
		if (a >= count || b >= count || c >= count) continue;
		dsu_join(parent, weight, a, b);
		dsu_join(parent, weight, a, c);
	}

	PlacedVertex[] order = alloc::new_array(allocator, PlacedVertex, (sz)count);
	defer alloc::free(allocator, order);
	foreach (usz i, position : positions) order[i] = { .at = position, .index = i };
	sort::quicksort(order, &by_position);

	usz run = 0;
	for (usz i = 1; i <= count; i++)
	{
		if (i < count && by_position(order[run], order[i]) == 0) continue;
		for (usz a = run; a < i; a++)
		{
			for (usz b = run; b < a; b++)
			{
				if (uvs[order[a].index] != uvs[order[b].index]) continue;
				dsu_join(parent, weight, order[a].index, order[b].index);
				break;
			}
		}
		run = i;
	}

	return number_shells(allocator, parent);
}

<* CSR vertex-neighbourhood graph built over exact-position weld classes. *>
struct MeshAdjacency
{
	uint[] class_of;   // weld class per vertex (owned)
	uint[] offsets;    // CSR row offsets, length classes + 1 (owned)
	uint[] neighbours; // unique neighbour weld classes per row (owned)
	uint[] first;      // lowest vertex index in each weld class (owned)
}

<* Return the vertex count this adjacency table covers. *>
fn usz MeshAdjacency.vertices(self) => self.class_of.len;

<* Return the number of distinct weld classes. *>
fn usz MeshAdjacency.classes(self) => self.offsets.len > 0 ? self.offsets.len - 1 : 0;

<* Return true when at least one undirected edge exists. *>
fn bool MeshAdjacency.usable(self) => self.neighbours.len > 0;

<*
 Return the neighbouring weld classes adjacent to `group`.

 @param group : "Weld class id"
 @require group + 1 < self.offsets.len : "Weld class out of range"

 @return "Borrowed slice of neighbour weld ids"
*>
fn uint[] MeshAdjacency.around(self, usz group)
{
	usz from = (usz)self.offsets[group];
	return self.neighbours[from : (usz)self.offsets[group + 1] - from];
}

<*
 Release memory owned by `self`.

 @param [&inout] self : "Adjacency table to free"
 @param [&inout] allocator : "Allocator passed to `build_adjacency`"
*>
fn void MeshAdjacency.free(&self, Allocator allocator)
{
	if (self.class_of.len > 0) alloc::free(allocator, self.class_of);
	if (self.offsets.len > 0) alloc::free(allocator, self.offsets);
	if (self.neighbours.len > 0) alloc::free(allocator, self.neighbours);
	if (self.first.len > 0) alloc::free(allocator, self.first);
	*self = {};
}

struct ClassEdge @local
{
	uint low;
	uint high;
}

fn int by_class_pair(ClassEdge a, ClassEdge b) @local
{
	if (a.low != b.low) return a.low < b.low ? -1 : 1;
	if (a.high != b.high) return a.high < b.high ? -1 : 1;
	return 0;
}

fn usz push_class_edge(ClassEdge[] edges, usz held, uint a, uint b) @local
{
	if (a == b) return held;
	edges[held] = a < b ? (ClassEdge){ .low = a, .high = b } : (ClassEdge){ .low = b, .high = a };
	return held + 1;
}

<*
 Build exact-position weld classes and deduplicated CSR neighbourhood edges.

 @param [&inout] allocator : "Owns returned arrays"
 @param [in] positions : "Vertex positions"
 @param [in] indices : "Flat triangle index buffer"

 @return "Owned `MeshAdjacency`; free with `MeshAdjacency.free`"
*>
fn MeshAdjacency build_adjacency(Allocator allocator, Vec3[] positions, uint[] indices)
{
	usz count = positions.len;
	if (count == 0) return {};

	uint[] class_of = alloc::new_array(allocator, uint, (sz)count);

	PlacedVertex[] order = alloc::new_array(allocator, PlacedVertex, (sz)count);
	defer alloc::free(allocator, order);
	foreach (usz i, position : positions) order[i] = { .at = position, .index = i };
	sort::quicksort(order, &by_position);

	usz groups = 0;
	for (usz i = 0; i < count; i++)
	{
		if (i > 0 && by_position(order[i - 1], order[i]) != 0) groups++;
		class_of[order[i].index] = (uint)groups;
	}
	groups++;

	uint[] first = alloc::new_array(allocator, uint, (sz)groups);
	first[..] = uint::max;
	for (usz v = 0; v < count; v++)
	{
		if (first[class_of[v]] == uint::max) first[class_of[v]] = (uint)v;
	}

	uint[] offsets = alloc::new_array(allocator, uint, (sz)groups + 1);
	usz sides = (indices.len / 3) * 3;
	if (sides == 0) return { .class_of = class_of, .offsets = offsets, .first = first };

	ClassEdge[] edges = alloc::new_array(allocator, ClassEdge, (sz)sides);
	defer alloc::free(allocator, edges);

	usz held = 0;
	for (usz t = 0; t + 2 < indices.len; t += 3)
	{
		usz a = (usz)indices[t];
		usz b = (usz)indices[t + 1];
		usz c = (usz)indices[t + 2];
		if (a >= count || b >= count || c >= count) continue;

		held = push_class_edge(edges, held, class_of[a], class_of[b]);
		held = push_class_edge(edges, held, class_of[b], class_of[c]);
		held = push_class_edge(edges, held, class_of[c], class_of[a]);
	}
	if (held == 0) return { .class_of = class_of, .offsets = offsets, .first = first };

	sort::quicksort(edges[:held], &by_class_pair);

	usz unique = 0;
	ClassEdge last = {};
	for (usz i = 0; i < held; i++)
	{
		ClassEdge edge = edges[i];
		if (unique > 0 && edge.low == last.low && edge.high == last.high) continue;
		edges[unique++] = edge;
		last = edge;
	}

	for (usz i = 0; i < unique; i++)
	{
		offsets[(usz)edges[i].low + 1]++;
		offsets[(usz)edges[i].high + 1]++;
	}
	for (usz g = 0; g < groups; g++) offsets[g + 1] += offsets[g];

	uint[] neighbours = alloc::new_array(allocator, uint, (sz)(unique * 2));
	uint[] cursor = alloc::new_array(allocator, uint, (sz)groups);
	defer alloc::free(allocator, cursor);
	cursor[:groups] = offsets[:groups];

	for (usz i = 0; i < unique; i++)
	{
		neighbours[cursor[edges[i].low]++] = edges[i].high;
		neighbours[cursor[edges[i].high]++] = edges[i].low;
	}

	return { .class_of = class_of, .offsets = offsets, .neighbours = neighbours, .first = first };
}

<* Symmetric CSR map of weld-class pairs that lie close in space yet far along the surface. *>
struct JoinedLayers
{
	uint[] offsets;  // CSR row offsets, length classes + 1 (owned)
	uint[] partners; // partner weld classes, both directions stored (owned)
}

<* Return the number of weld classes covered. *>
fn usz JoinedLayers.classes(self) => self.offsets.len > 0 ? self.offsets.len - 1 : 0;

<*
 Return layer partners near `group` in space but separated along the mesh surface.

 @param group : "Weld class id"

 @return "Borrowed slice of partner weld ids (empty if out of range)"
*>
fn uint[] JoinedLayers.around(self, usz group)
{
	if (group + 1 >= self.offsets.len) return {};
	usz from = (usz)self.offsets[group];
	return self.partners[from : (usz)self.offsets[group + 1] - from];
}

<*
 Release memory owned by `self`.

 @param [&inout] self : "Layer map to free"
 @param [&inout] allocator : "Allocator passed to `build_joined_layers`"
*>
fn void JoinedLayers.free(&self, Allocator allocator)
{
	if (self.offsets.len > 0) alloc::free(allocator, self.offsets);
	if (self.partners.len > 0) alloc::free(allocator, self.partners);
	*self = {};
}

struct LayerCell @local
{
	int x;
	int y;
	int z;
	uint group;
}

fn int by_layer_cell(LayerCell a, LayerCell b) @local
{
	if (a.x != b.x) return a.x < b.x ? -1 : 1;
	if (a.y != b.y) return a.y < b.y ? -1 : 1;
	if (a.z != b.z) return a.z < b.z ? -1 : 1;
	return a.group < b.group ? -1 : (a.group > b.group ? 1 : 0);
}

fn usz first_in_layer_cell(LayerCell[] cells, int x, int y, int z) @local
{
	LayerCell probe = { x, y, z, 0 };
	usz low = 0;
	usz high = cells.len;
	while (low < high)
	{
		usz mid = (low + high) / 2;
		if (by_layer_cell(cells[mid], probe) < 0)
		{
			low = mid + 1;
		}
		else
		{
			high = mid;
		}
	}
	return low;
}

<*
 Find weld-class pairs closer than `gap` in space whose shortest surface path exceeds
 `detour` times their spatial distance (or lies on a disconnected component).

 @param [&inout] allocator : "Owns returned arrays"
 @param [in] positions : "Vertex positions"
 @param [&in] around : "Weld classes and neighbourhood built from the same mesh"
 @param gap : "Maximum spatial separation in model units"
 @param detour : "Surface-to-Euclidean distance ratio threshold"

 @return "Owned `JoinedLayers`; free with `JoinedLayers.free`"
*>
fn JoinedLayers build_joined_layers(
	Allocator allocator,
	Vec3[] positions,
	MeshAdjacency* around,
	float gap,
	float detour)
{
	usz classes = around.classes();
	if (classes == 0 || gap <= 0.0f || around.first.len != classes) return {};

	Vec3[] point = alloc::new_array(allocator, Vec3, (sz)classes);
	defer alloc::free(allocator, point);
	for (usz c = 0; c < classes; c++) point[c] = positions[around.first[c]];

	LayerCell[] cells = alloc::new_array(allocator, LayerCell, (sz)classes);
	defer alloc::free(allocator, cells);
	for (usz c = 0; c < classes; c++)
	{
		Vec3 p = point[c] / gap;
		cells[c] = { (int)math::floor(p.x), (int)math::floor(p.y), (int)math::floor(p.z), (uint)c };
	}
	sort::quicksort(cells, &by_layer_cell);

	float[] distance = alloc::new_array(allocator, float, (sz)classes);
	defer alloc::free(allocator, distance);
	uint[] stamp = alloc::new_array(allocator, uint, (sz)classes);
	defer alloc::free(allocator, stamp);

	List {uint} near;
	near.init(allocator);
	defer near.free();
	List {uint} queue;
	queue.init(allocator);
	defer queue.free();
	List {uint} pairs;
	pairs.init(allocator);
	defer pairs.free();

	for (usz a = 0; a < classes; a++)
	{
		Vec3 at = point[a];
		Vec3 scaled = at / gap;
		int cx = (int)math::floor(scaled.x);
		int cy = (int)math::floor(scaled.y);
		int cz = (int)math::floor(scaled.z);

		near.clear();
		float farthest = 0.0f;
		for (int dx = -1; dx <= 1; dx++)
		{
			for (int dy = -1; dy <= 1; dy++)
			{
				for (int dz = -1; dz <= 1; dz++)
				{
					for (usz i = first_in_layer_cell(cells, cx + dx, cy + dy, cz + dz); i < cells.len; i++)
					{
						LayerCell cell = cells[i];
						if (cell.x != cx + dx || cell.y != cy + dy || cell.z != cz + dz) break;
						if ((usz)cell.group <= a) continue;
						float apart = (point[cell.group] - at).length();
						if (apart >= gap) continue;
						near.push(cell.group);
						farthest = math::max(farthest, apart);
					}
				}
			}
		}
		if (near.len() == 0) continue;

		float radius = farthest * detour;
		uint mark = (uint)a + 1;
		stamp[a] = mark;
		distance[a] = 0.0f;
		queue.clear();
		queue.push((uint)a);
		for (sz next = 0; next < queue.len(); next++)
		{
			uint from = queue[next];
			float here = distance[from];
			foreach (to : around.around(from))
			{
				float step = here + (point[to] - point[from]).length();
				if (step > radius) continue;
				if (stamp[to] == mark && distance[to] <= step) continue;
				stamp[to] = mark;
				distance[to] = step;
				queue.push(to);
			}
		}

		foreach (b : near)
		{
			float apart = (point[b] - at).length();
			if (stamp[b] == mark && distance[b] <= apart * detour) continue;
			pairs.push((uint)a);
			pairs.push(b);
		}
	}

	JoinedLayers joined;
	uint[] offsets = alloc::new_array(allocator, uint, (sz)classes + 1);
	joined.offsets = offsets;
	sz count = pairs.len() / 2;
	for (sz i = 0; i < count; i++)
	{
		offsets[(usz)pairs[2 * i] + 1]++;
		offsets[(usz)pairs[2 * i + 1] + 1]++;
	}
	for (usz c = 0; c < classes; c++) offsets[c + 1] += offsets[c];
	if (count == 0) return joined;

	uint[] partners = alloc::new_array(allocator, uint, (sz)(count * 2));
	uint[] cursor = alloc::new_array(allocator, uint, (sz)classes);
	defer alloc::free(allocator, cursor);
	cursor[..] = offsets[:classes];
	for (sz i = 0; i < count; i++)
	{
		uint low = pairs[2 * i];
		uint high = pairs[2 * i + 1];
		partners[cursor[low]++] = high;
		partners[cursor[high]++] = low;
	}
	joined.partners = partners;
	return joined;
}

<* X-sorted vertex index enabling fast reflection queries across a symmetry plane. *>
struct MirrorLookup
{
	PlacedVertex[] order; // vertices sorted ascending by x (owned)
	Vec3 point;           // point lying on the symmetry plane
	Vec3 normal;          // unit plane normal
	float tolerance;      // maximum distance to accept a reflected twin
}

fn int by_vertex_x(PlacedVertex a, PlacedVertex b) @local
{
	if (a.at.x != b.at.x) return a.at.x < b.at.x ? -1 : 1;
	return 0;
}

<*
 Build an acceleration table for finding vertex reflections across `(point, normal)`.

 @param [&inout] allocator : "Owns sorted vertex array"
 @param [in] positions : "Vertex positions"
 @param point : "Point on the symmetry plane"
 @param normal : "Unit normal of the symmetry plane"
 @param tolerance : "Maximum Euclidean distance to a valid twin"

 @return "Owned `MirrorLookup`; free with `MirrorLookup.free`"
*>
fn MirrorLookup build_mirror_lookup(
	Allocator allocator,
	Vec3[] positions,
	Vec3 point,
	Vec3 normal,
	float tolerance)
{
	PlacedVertex[] order = alloc::new_array(allocator, PlacedVertex, (sz)positions.len);
	foreach (usz i, position : positions) order[i] = { .at = position, .index = i };
	sort::quicksort(order, &by_vertex_x);
	return {
		.order = order,
		.point = point,
		.normal = normal,
		.tolerance = tolerance > 0.0f ? tolerance : 0.0f,
	};
}

<*
 Release memory owned by `self`.

 @param [&inout] self : "Mirror lookup to free"
 @param [&inout] allocator : "Allocator passed to `build_mirror_lookup`"
*>
fn void MirrorLookup.free(&self, Allocator allocator)
{
	if (self.order.len > 0) alloc::free(allocator, self.order);
	*self = {};
}

<*
 Find the vertex index nearest `at` reflected across `self`'s plane within `tolerance`,
 or `-1` when none falls inside tolerance.

 @param [&in] self : "Mirror lookup table"
 @param at : "Source position to reflect"

 @return "Vertex index of the nearest twin, or `-1`"
*>
fn sz MirrorLookup.twin_of(&self, Vec3 at)
{
	if (self.order.len == 0) return -1;

	Vec3 want = at - self.normal * (2.0f * (at - self.point).dot(self.normal));
	float tolerance = self.tolerance;

	usz low = 0;
	usz high = self.order.len;
	while (low < high)
	{
		usz mid = (low + high) / 2;
		if (self.order[mid].at.x < want.x - tolerance)
		{
			low = mid + 1;
		}
		else
		{
			high = mid;
		}
	}

	sz best = -1;
	float nearest = tolerance * tolerance;
	for (usz i = low; i < self.order.len && self.order[i].at.x <= want.x + tolerance; i++)
	{
		Vec3 gap = self.order[i].at - want;
		float span = gap.dot(gap);
		if (span > nearest) continue;
		nearest = span;
		best = (sz)self.order[i].index;
	}
	return best;
}
