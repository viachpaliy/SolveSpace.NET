# SolveSpace.Net

A modular C# (.NET 8) library ported from the geometric algorithms of [SolveSpace](https://github.com/solvespace/solvespace).
It consists of four assemblies, each depending only on the ones before it:

```
SolveSpace.Geometry ← SolveSpace.Sketch ← SolveSpace.Surfaces ← SolveSpace.Shells
(primitives)          (2D sketch           (3D srf algorithms)   (shells with trim
                       algorithms)                                curves, Booleans)
```

## 1. SolveSpace.Geometry — geometric primitives

| Type | What it is | Source |
|---|---|---|
| `Vector`, `Vector4`, `Point2d`, `Quaternion` | vectors, homogeneous coordinates, rotations; line and plane intersections, projections | `dsc.h`, `util.cpp` |
| `BBox`, `RgbaColor` | bounding box, color | `dsc.h`, `util.cpp` |
| `SEdge`, `SPoint` | line segment (with the `EdgeCrosses` intersection test), contour vertex | `polygon.h`, `polygon.cpp` |
| `STriangle` | triangle: normal, area, point-in-triangle, ray casting (Möller–Trumbore) | `polygon.cpp` |
| `Bernstein` | Bernstein basis up to degree 3 and its derivatives | `srf/ratpoly.cpp` |
| `SBezier` | rational Bézier curve of degree 1–3: evaluation, tangent, closest point (Newton), de Casteljau subdivision, piecewise-linear approximation within a chord tolerance, curve–curve intersections, exact circular arcs | `srf/ratpoly.cpp`, `srf/curve.cpp` |
| `Eps`, `Tolerances` | tolerances (`LENGTH_EPS` etc.), chord tolerance and `MaxSegments` | `defs.h` |

## 2. SolveSpace.Sketch — 2D sketch algorithms

| Type | What it is | Source |
|---|---|---|
| `SEdgeList` | assembling edges into closed contours, counting intersections, removing duplicates, merging collinear segments | `polygon.cpp` |
| `SContour`, `SPolygon` | area, winding direction, point-in-polygon, fixing directions (outer contours and holes), self-intersection, offset curves (cutter radius compensation) | `polygon.cpp` |
| `KdNodeEdges` | kd-tree of edges for fast intersection tests | `polygon.cpp` |
| `SBezierList`, `SBezierLoop`, `SBezierLoopSet`, `SBezierLoopSetSet` | assembling curves into loops, the plane of the curves, grouping outer loops with their holes | `srf/curve.cpp` |
| `Solver.Expr`, `Solver.Param` | symbolic expressions with exact partial derivatives | `expr.cpp` |
| `Solver.ConstraintSystem` | solver: Newton's method with a minimum-norm step and backtracking, `a = b` substitution, separate solving of single-unknown equations, Jacobian rank, degrees of freedom, detection of redundant constraints | `system.cpp` |
| `Solver.Sketch2D` | a sketch in a workplane: points, line segments, circles, arcs and constraints (coincidence, distance, horizontal/vertical, parallel, perpendicular, angle, equal length, point on line/circle, diameter, midpoint, symmetry, arc–line tangency) | `constrainteq.cpp` |

## 3. SolveSpace.Surfaces — 3D srf algorithms

| Type | What it is | Source |
|---|---|---|
| `SSurface` | rational Bézier surface (up to 3×3): point, tangents, normal, second derivatives, second fundamental form; extrusion, revolution (including helical) and plane surfaces; point projection (Newton), line intersection, point on three surfaces, intersection point with a curve; splitting in half; intersection of a line with an untrimmed surface by recursive subdivision | `srf/surface.cpp`, `srf/ratpoly.cpp`, `srf/raycast.cpp` |
| `Triangulation` | ear-clipping triangulation with bridges to holes, triangulation with a UV grid for curved surfaces, triangulation of a planar polygon in 3D | `srf/triangulate.cpp` |
| `SMesh` | mesh: volume, area, center of mass, transforms, finding the first face hit by a ray, watertightness check, STL output | `mesh.cpp` |
| `SolidBuilder` | solids of extrusion and revolution from curve loops (a closed mesh plus exact side surfaces), tessellation of a surface trimmed by a UV polygon | based on `SShell::MakeFromExtrusionOf` / `MakeFromRevolutionOf` |

## 4. SolveSpace.Shells — shells with trim curves and Boolean operations

| Type | What it is | Source |
|---|---|---|
| `SShell` | shell: trimmed surfaces and curves that together form the closed boundary of a solid. Construction by extrusion, full, partial and helical revolution; transforms (translation, rotation, scaling, mirroring); assembly without intersection (`MakeFromAssemblyOf`); **union, difference, intersection** (`Union`, `Difference`, `Intersection`, `MakeFromBoolean`); merging of coplanar faces; triangulation into a closed mesh; trim curves of faces lying in a given plane (for sections) | `srf/shell.cpp`, `srf/boolean.cpp`, `srf/merge.cpp` |
| `ShellSurface` | shell surface with a list of `STrimBy` trims: trim edges in xyz/uv, triangulation of the trimmed surface, line intersection (closed-form for planes and cylinders, recursive subdivision otherwise), surface–surface intersection — exact cases (plane–plane, plane–extrusion, two coaxial extrusions) and marching along the intersection curve (including from points of tangency, using the second fundamental form), trimming a surface for a Boolean operation | `srf/surface.cpp`, `srf/surfinter.cpp`, `srf/raycast.cpp`, `srf/boolean.cpp` |
| `SCurve`, `SCurvePt`, `STrimBy` | trim curve (exact `SBezier` and/or piecewise-linear) between two surfaces; splitting a curve against the surfaces of another shell with point refinement, removal of redundant short segments; a curve segment that trims a surface | `srf/curve.cpp`, `srf/boolean.cpp` |
| `SBspUv` | 2D BSP tree of a trim polygon in (u, v) space: whether a point/edge is inside, outside or on an edge (with tolerances in xyz) | `srf/boolean.cpp` |
| `SInter`, `MarchPoint` | intersection point of a line with a surface; start/end point of marching | `srf/surface.h` |
| `IdList<T>` | a list ordered by handle (`hSCurve`, `hSSurface`), with lookup by handle | `dsc.h` |

Edge classification (`SShell.ClassifyEdge`) distinguishes an edge lying on an edge of the shell
(including tangent faces and "knife" edges where more than two faces meet), an edge lying on a
face, and otherwise an inside or outside position determined by ray casting.

## Example: sketch → solve → solid

```csharp
using SolveSpace.Geometry;
using SolveSpace.Sketch.Solver;
using SolveSpace.Surfaces;

var sk = new Sketch2D();
var p0 = sk.AddPoint(0, 0); var p1 = sk.AddPoint(9.7, 0.4);
var p2 = sk.AddPoint(10.3, 5.2); var p3 = sk.AddPoint(0.2, 4.6);
p0.Fixed = true;
var a = sk.AddLine(p0, p1); var b = sk.AddLine(p1, p2);
var c = sk.AddLine(p2, p3); var d = sk.AddLine(p3, p0);
sk.Horizontal(a); sk.Horizontal(c); sk.Vertical(b); sk.Vertical(d);
sk.Length(a, 10); sk.Length(b, 5);

var hole = sk.AddCircle(sk.AddPoint(5.2, 2.4), 1.3);
sk.Diameter(hole, 2);
sk.AtMidpoint(hole.Center, sk.AddLine(p0, p2, construction: true));

SolveReport r = sk.Solve();          // r.Result == Okay, r.Dof == 0

Solid plate = SolidBuilder.Extrude(sk.ToBeziers(), Vector.Zero, new Vector(0, 0, 2));
Console.WriteLine(plate.Volume);     // ≈ (50 − π)·2
using var f = File.CreateText("plate.stl");
plate.Mesh.WriteStl(f);
```

## Example: Boolean operations

```csharp
using SolveSpace.Geometry;
using SolveSpace.Shells;
using SolveSpace.Sketch;

static SBezierList Rect(double x0, double y0, double x1, double y1)
{
    var p = new[] { new Vector(x0, y0, 0), new Vector(x1, y0, 0), new Vector(x1, y1, 0), new Vector(x0, y1, 0) };
    var l = new SBezierList();
    for (int i = 0; i < 4; i++) l.L.Add(SBezier.From(p[i], p[(i + 1) % 4]));
    return l;
}

var grey = RgbaColor.From(100, 100, 100);
var box = new SShell();
box.MakeFromExtrusionOf(SShell.LoopSetFrom(Rect(0, 0, 10, 10)), Vector.Zero, new Vector(0, 0, 10), grey);

var circle = new SBezierList();
circle.L.AddRange(SBezier.CircleArcs(new Vector(5, 5, 0), Vector.UnitZ, new Vector(8, 5, 0), 2 * Math.PI));
var cyl = new SShell();
cyl.MakeFromExtrusionOf(SShell.LoopSetFrom(circle), new Vector(0, 0, -5), new Vector(0, 0, 15), grey);

SShell holed = SShell.Difference(box, cyl);      // a cube with a through hole
// holed.BooleanFailed == false; the trim curves of the hole are exact circles
var mesh = holed.ToMesh();                        // a closed mesh
Console.WriteLine(mesh.CalculateVolumeByTetrahedra());   // ≈ 1000 − 90π
```

For loops passed to `MakeFromExtrusionOf` / `MakeFromRevolutionOf`, use `SShell.LoopSetFrom`:
it assembles the curves into loops, winds holes opposite to the outer contours and sets the
normal of the set the way SolveSpace expects.

## Building and testing

```
cd csharp
dotnet build SolveSpace.Net.slnx
dotnet test  SolveSpace.Net.slnx
```

The tests (`tests/SolveSpace.Tests`, xUnit) check every part against exact answers: arcs lie on
their circle, a 3-4-5 triangle comes out right-angled, the volume of solids of revolution matches
Pappus's theorem, the volume of a sphere matches the formula, solid meshes are closed (not a
single "naked" edge), and so on. For Boolean operations they check exact volumes for cubes,
identities such as V(A − B) + V(A ∩ B) = V(A) for a cube with a cylinder and with a sphere,
convergence to the exact volume of the intersection of two perpendicular cylinders (the
intersection curve is found by marching), chains of operations, mirrored and translated shells,
and the watertightness of every resulting mesh.

The solution file uses the `.slnx` format; it requires .NET SDK 9.0.200 or newer (or Visual
Studio 17.13+). The projects can also be built individually through their `.csproj` files.

## Differences from SolveSpace and limitations

- **Boolean operations on meshes** (`SMesh`, `bsp.cpp`) are not ported; Boolean operations
  are performed on exact shells (`SolveSpace.Shells`). `SolidBuilder` remains a simpler
  alternative: a mesh with exact but untrimmed side surfaces.
- **Degenerate configurations** in Boolean operations are handled the same way as in
  SolveSpace and may fail: for example, surfaces that touch along a curve or at a point (two
  cylinders of equal radius with intersecting axes), or seams of a solid of revolution lying
  exactly in the plane of a face of another solid. In that case `SShell.BooleanFailed` is set
  and the resulting mesh may not be closed. Shifting one of the solids by a small amount
  usually helps.
- **Shells are not linked to a sketch:** faces (`Face`) receive the entity identifier of the
  curve (`SBezier.Entity`) or values passed explicitly, rather than being renumbered by a group
  as in SolveSpace. Computation is single-threaded (in SolveSpace some loops are parallelized
  with OpenMP).
- `SShell.Union`/`Difference`/`Intersection` merge coplanar faces after the operation (as
  SolveSpace does) and, unlike SolveSpace, remove empty surfaces and unused curves;
  `MakeFromBoolean` performs only the operation itself.
- **The solver uses dense linear algebra** (Gaussian elimination with pivoting, a
  minimum-norm step via the normal equations) instead of Eigen's sparse QR. This is enough for
  sketches with hundreds of unknowns; very large systems will be slower.
- **The sketch is two-dimensional:** constraints are written for a workplane; 3D entities,
  normals and workplanes as unknowns are not supported.
- **SolveSpace's global settings** (`SS.ChordTolMm()`, `SS.GetMaxSegments()`) are replaced by
  the static class `Tolerances` (0.1 mm and 64 by default), and methods accept the tolerance
  explicitly.
- **The contour direction convention is the same as in SolveSpace:** `FixContourDirections`
  makes outer contours run clockwise with respect to `Normal` (positive area by the
  formula ∑v·du).

## License

The code is derived from SolveSpace and is therefore distributed under the terms of GPLv3 (see
[LICENSE](https://github.com/viachpaliy/SolveSpace.NET/blob/main/LICENSE)).
