using SolveSpace.Geometry;
using SolveSpace.Shells;
using SolveSpace.Sketch;
using SolveSpace.Surfaces;

namespace SolveSpace.Tests;

public class ShellTests
{
    private static readonly RgbaColor Grey = RgbaColor.From(100, 100, 100);

    private static SBezierList Rect(double x0, double y0, double x1, double y1)
    {
        var p = new[] { new Vector(x0, y0, 0), new Vector(x1, y0, 0), new Vector(x1, y1, 0), new Vector(x0, y1, 0) };
        var l = new SBezierList();
        for (int i = 0; i < 4; i++) l.L.Add(SBezier.From(p[i], p[(i + 1) % 4]));
        return l;
    }

    private static SBezierList Circle(Vector center, Vector normal, Vector start)
    {
        var l = new SBezierList();
        l.L.AddRange(SBezier.CircleArcs(center, normal, start, 2 * Math.PI));
        return l;
    }

    private static SShell Extrude(SBezierList curves, Vector t0, Vector t1)
    {
        var sh = new SShell();
        sh.MakeFromExtrusionOf(SShell.LoopSetFrom(curves), t0, t1, Grey);
        return sh;
    }

    private static SShell Box(double x0, double y0, double z0, double x1, double y1, double z1) =>
        Extrude(Rect(x0, y0, x1, y1), new Vector(0, 0, z0), new Vector(0, 0, z1));

    /// <summary>A profile in the xz plane (drawn in xy, rotated about x).</summary>
    private static SBezierList InXz(SBezierList l) =>
        new(l.L.Select(b => b.TransformedBy(Vector.Zero, Quaternion.From(Vector.UnitX, Math.PI / 2), 1)));

    private static SShell Sphere(Vector center, double r)
    {
        var l = new SBezierList();
        l.L.AddRange(SBezier.CircleArcs(Vector.Zero, Vector.UnitY.Negated(), new Vector(0, 0, -r), Math.PI));
        l.L.Add(SBezier.From(new Vector(0, 0, r), new Vector(0, 0, -r)));
        var sph = new SShell();
        sph.MakeFromRevolutionOf(SShell.LoopSetFrom(l), Vector.Zero, Vector.UnitZ, Grey);
        var moved = new SShell();
        moved.MakeFromTransformationOf(sph, center, Quaternion.From(Vector.UnitZ, 0.2), 1);
        return moved;
    }

    /// <summary>Triangulate, and check that the mesh is watertight with outward normals.</summary>
    private static double Volume(SShell sh)
    {
        Assert.False(sh.BooleanFailed);
        var m = new SMesh();
        Assert.True(sh.TriangulateInto(m));
        Assert.NotEmpty(m.L);
        Assert.Equal(0, m.CountNakedEdges());
        double v = m.CalculateVolumeByTetrahedra();
        Assert.True(v > 0, $"volume {v} should be positive (outward normals)");
        return v;
    }

    /// <summary>Every trim edge of the shell is shared by exactly two trims, running opposite
    /// ways.</summary>
    private static void AssertClosedTrims(SShell sh)
    {
        var sel = new SEdgeList();
        sh.MakeEdgesInto(sel);
        foreach (SEdge e in sel.L)
        {
            int opposite = sel.L.Count(o => o.A.Equals(e.B) && o.B.Equals(e.A));
            Assert.Equal(1, opposite);
        }
    }

    [Fact]
    public void ExtrudedBoxShell()
    {
        SShell box = Box(0, 0, 0, 10, 10, 10);
        Assert.Equal(6, box.Surfaces.Count);
        Assert.Equal(12, box.Curves.Count);
        Assert.All(box.Surfaces, s => Assert.Equal(4, s.Trim.Count));
        // Every curve trims two different surfaces.
        Assert.All(box.Curves, c => Assert.NotEqual(c.SurfA, c.SurfB));
        AssertClosedTrims(box);
        Assert.Equal(1000, Volume(box), 6);

        // Outward normals: at the center of each face, the normal points away from the box.
        Vector center = new(5, 5, 5);
        foreach (ShellSurface s in box.Surfaces)
        {
            SMesh m = new();
            Assert.True(s.TriangulateInto(box, m));
            foreach (STriangle t in m.L)
            {
                Vector c = t.A.Plus(t.B).Plus(t.C).ScaledBy(1.0 / 3);
                Assert.True(t.Normal().Dot(c.Minus(center)) > 0);
            }
        }
    }

    [Fact]
    public void ExtrudedCylinderWithHole()
    {
        var curves = Circle(Vector.Zero, Vector.UnitZ, new Vector(5, 0, 0));
        curves.L.AddRange(Circle(Vector.Zero, Vector.UnitZ, new Vector(2, 0, 0)).L);
        SShell tube = Extrude(curves, Vector.Zero, new Vector(0, 0, 4));
        AssertClosedTrims(tube);
        double exact = Math.PI * (25 - 4) * 4;
        double v = Volume(tube);
        Assert.InRange(v, exact * 0.95, exact * 1.05);
    }

    [Theory]
    [InlineData(CombineAs.Union, 2000 - 125)]
    [InlineData(CombineAs.Difference, 1000 - 125)]
    [InlineData(CombineAs.Intersection, 125)]
    public void BooleansOfBoxes(CombineAs op, double expected)
    {
        SShell a = Box(0, 0, 0, 10, 10, 10), b = Box(5, 5, 5, 15, 15, 15);
        SShell r = SShell.Combine(a, b, op);
        AssertClosedTrims(r);
        Assert.Equal(expected, Volume(r), 6);
    }

    [Fact]
    public void FlushUnionMergesCoplanarFaces()
    {
        SShell r = SShell.Union(Box(0, 0, 0, 10, 10, 10), Box(10, 0, 0, 20, 10, 10));
        // One box, 20 x 10 x 10: the coplanar faces merge, and the shared face disappears.
        Assert.Equal(6, r.Surfaces.Count);
        Assert.Equal(2000, Volume(r), 6);

        SShell unmerged = SShell.Union(Box(0, 0, 0, 10, 10, 10), Box(10, 0, 0, 20, 10, 10), mergeCoincident: false);
        Assert.True(unmerged.Surfaces.Count > 6);
        Assert.Equal(2000, Volume(unmerged), 6);
    }

    [Fact]
    public void BoxAndCylinder()
    {
        SShell box = Box(0, 0, 0, 10, 10, 10);
        SShell cyl = Extrude(Circle(new Vector(5, 5, 0), Vector.UnitZ, new Vector(8, 5, 0)),
                             new Vector(0, 0, -5), new Vector(0, 0, 15));
        double hole = Math.PI * 9 * 10;

        double diff = Volume(SShell.Difference(box, cyl));
        double inter = Volume(SShell.Intersection(box, cyl));
        double union = Volume(SShell.Union(box, cyl));

        // The pieces add up exactly; each is right to within the chord tolerance.
        Assert.Equal(1000, diff + inter, 6);
        Assert.InRange(inter, hole * 0.95, hole);
        Assert.Equal(union, Volume(cyl) - inter + 1000, 6);
    }

    [Fact]
    public void CrossingCylindersMarchIntersection()
    {
        // Radius 2 along z, radius 3 along x; their axes meet. Curved-curved intersection,
        // found numerically by marching.
        SShell cz = Extrude(Circle(new Vector(5, 5, 0), Vector.UnitZ, new Vector(7, 5, 0)),
                            new Vector(0, 0, -5), new Vector(0, 0, 15));
        SShell cx = Extrude(Circle(new Vector(-5, 5, 5), Vector.UnitX, new Vector(-5, 5, 8)),
                            Vector.Zero, new Vector(20, 0, 0));

        SShell inter = SShell.Intersection(cz, cx);
        Assert.Contains(inter.Curves, c => !c.IsExact);
        double vi = Volume(inter);

        // V = integral over -2..2 of 2 sqrt(4 - y^2) * 2 sqrt(9 - y^2) dy
        const int n = 20000;
        double exact = 0;
        for (int i = 0; i < n; i++)
        {
            double y = -2 + (i + 0.5) * 4.0 / n;
            exact += 4 * Math.Sqrt(Math.Max(0, 4 - y * y)) * Math.Sqrt(9 - y * y) * 4.0 / n;
        }
        Assert.InRange(vi, exact * 0.93, exact * 1.01);

        double vd = Volume(SShell.Difference(cz, cx));
        double vu = Volume(SShell.Union(cz, cx));
        double vz = Volume(cz), vx = Volume(cx);
        Assert.Equal(vz, vd + vi, vz * 0.02);
        Assert.Equal(vz + vx - vi, vu, vu * 0.02);
    }

    [Fact]
    public void RevolvedSolids()
    {
        // A washer: a rectangle at radius 3..6, height 2, revolved a full turn.
        var washer = new SShell();
        washer.MakeFromRevolutionOf(SShell.LoopSetFrom(InXz(Rect(3, 0, 6, 2))), Vector.Zero, Vector.UnitZ, Grey);
        AssertClosedTrims(washer);
        double washerExact = Math.PI * (36 - 9) * 2;
        Assert.Equal(washerExact, Volume(washer), washerExact * 1e-3);

        // A partial revolution, 135 degrees, has two planar caps.
        var part = new SShell();
        part.MakeFromHelicalRevolutionOf(SShell.LoopSetFrom(InXz(Rect(3, 0, 6, 2))), Vector.Zero, Vector.UnitZ, Grey,
                                         0, Math.PI * 0.75);
        Assert.Equal(Math.PI * (36 - 9) * 2 * 0.375, Volume(part), 0.5);

        // A helix of two turns, rising 10.
        var helix = new SShell();
        helix.MakeFromHelicalRevolutionOf(SShell.LoopSetFrom(InXz(Rect(3, 0, 6, 2))), Vector.Zero, Vector.UnitZ, Grey,
                                          0, Math.PI * 4, 0, 10);
        double exact = Math.PI * (36 - 9) * 2 * 2;
        Assert.InRange(Volume(helix), exact * 0.98, exact * 1.02);
    }

    [Fact]
    public void LatheCylinderSurfacesAreFirstOrder()
    {
        // A rectangle touching the axis: the lines revolve into planes and a cylinder, which
        // are rewritten as degree (1, 1) and as surfaces of extrusion.
        var lathe = new SShell();
        lathe.MakeFromRevolutionOf(SShell.LoopSetFrom(InXz(Rect(0, 0, 3, 5))), Vector.Zero, Vector.UnitZ, Grey);
        Assert.Equal(4, lathe.Surfaces.Count(s => s.IsPlane && Math.Abs(s.S.NormalAt(0.5, 0.5).WithMagnitude(1).Z) > 0.99 &&
                                                  s.S.PointAt(0.5, 0.5).Z > 4));
        Assert.Equal(4, lathe.Surfaces.Count(s => s.S.IsCylinder(out _, out _, out _, out _, out _)));
        double exact = Math.PI * 9 * 5;
        Assert.InRange(Volume(lathe), exact * 0.95, exact);
    }

    [Fact]
    public void BoxAndSphere()
    {
        SShell box = Box(0, 0, 0, 10, 10, 10);
        SShell sph = Sphere(new Vector(5.3, 4.6, 10.2), 4);
        double vs = Volume(sph);
        Assert.InRange(vs, 4.0 / 3 * Math.PI * 64 * 0.9, 4.0 / 3 * Math.PI * 64);

        double diff = Volume(SShell.Difference(box, sph));
        double inter = Volume(SShell.Intersection(box, sph));
        Assert.Equal(1000, diff + inter, 6);
        // A little less than half the sphere is inside the box.
        Assert.InRange(inter, vs * 0.4, vs * 0.5);
        Assert.Equal(1000 + vs - inter, Volume(SShell.Union(box, sph)), 1.0);
    }

    [Fact]
    public void ChainedBooleans()
    {
        SShell box = Box(0, 0, 0, 10, 10, 10), box2 = Box(5, 5, 5, 15, 15, 15);
        SShell cx = Extrude(Circle(new Vector(-5, 5, 5), Vector.UnitX, new Vector(-5, 5, 7)),
                            Vector.Zero, new Vector(20, 0, 0));
        SShell d1 = SShell.Difference(SShell.Union(box, box2), cx);
        double v1 = Volume(d1);
        // The hole runs 10 through the first box and 5 along an edge of the second, where a
        // quarter of it is inside.
        double hole = Math.PI * 4 * (10 + 5 / 4.0);
        Assert.InRange(v1, 1875 - hole, 1875 - hole * 0.95);

        SShell sph = Sphere(new Vector(5.3, 4.6, 10.2), 4);
        double vd = Volume(SShell.Difference(d1, sph));
        double vi = Volume(SShell.Intersection(d1, sph));
        Assert.Equal(v1, vd + vi, 0.5);
    }

    [Fact]
    public void TransformationAndAssembly()
    {
        SShell box = Box(0, 0, 0, 10, 10, 10);
        SShell cyl = Extrude(Circle(new Vector(5, 5, 0), Vector.UnitZ, new Vector(8, 5, 0)),
                             new Vector(0, 0, -5), new Vector(0, 0, 15));
        SShell holed = SShell.Difference(box, cyl);
        double v = Volume(holed);

        // Rotated and translated, then mirrored: still a valid shell with the same volume.
        var moved = new SShell();
        moved.MakeFromTransformationOf(holed, new Vector(1, 2, 3), Quaternion.From(new Vector(1, 1, 0), 0.7), 1);
        Assert.Equal(v, Volume(moved), 1e-6);
        var mirrored = new SShell();
        mirrored.MakeFromTransformationOf(holed, Vector.Zero, Quaternion.Identity, -1);
        Assert.Equal(v, Volume(mirrored), 1e-6);
        var scaled = new SShell();
        scaled.MakeFromTransformationOf(box, Vector.Zero, Quaternion.Identity, 2);
        Assert.Equal(8000, Volume(scaled), 6);

        // An assembly just collects the surfaces; it can be used in further Booleans.
        var far = new SShell();
        far.MakeFromTransformationOf(box, new Vector(50, 0, 0), Quaternion.Identity, 1);
        var asm = new SShell();
        asm.MakeFromAssemblyOf(box, far);
        Assert.Equal(12, asm.Surfaces.Count);
        Assert.Equal(2000, Volume(asm), 6);
        Assert.Equal(1000 + v, Volume(SShell.Difference(asm, cyl)), 6);
    }

    [Fact]
    public void BspClassifiesPointsOfTrimPolygon()
    {
        // A square in the uv space of a plane. Trim polygons run clockwise in uv: the inside
        // is to the right of the edges.
        SSurface plane = SSurface.FromPlane(Vector.Zero, new Vector(10, 0, 0), new Vector(0, 10, 0));
        var el = new SEdgeList();
        var p = new[] { new Vector(0.2, 0.2, 0), new Vector(0.8, 0.2, 0), new Vector(0.8, 0.8, 0), new Vector(0.2, 0.8, 0) };
        for (int i = 0; i < 4; i++) el.AddEdge(p[(i + 1) % 4], p[i]);
        SBspUv bsp = SBspUv.From(el, plane)!;

        Assert.Equal(BspClass.Inside, bsp.ClassifyPoint(new Point2d(0.5, 0.5), default, plane));
        Assert.Equal(BspClass.Outside, bsp.ClassifyPoint(new Point2d(0.9, 0.5), default, plane));
        Assert.Equal(BspClass.Outside, bsp.ClassifyPoint(new Point2d(0.1, 0.1), default, plane));
        Assert.Equal(BspClass.EdgeParallel, bsp.ClassifyEdge(new Point2d(0.6, 0.2), new Point2d(0.3, 0.2), plane));
        Assert.Equal(BspClass.EdgeAntiparallel, bsp.ClassifyEdge(new Point2d(0.3, 0.2), new Point2d(0.6, 0.2), plane));
        // 0.05 in uv is 0.5 mm here.
        Assert.Equal(0.5, bsp.MinimumDistanceToEdge(new Point2d(0.5, 0.25), plane), 6);
    }

    [Fact]
    public void ClassifyPointsByRayCasting()
    {
        SShell box = Box(0, 0, 0, 10, 10, 10);
        box.MakeClassifyingBsps(null);
        var il = new List<SInter>();
        box.AllPointsIntersecting(new Vector(5, 5, -1), new Vector(5, 5, 11), il, asSegment: true, trimmed: true, inclTangent: false);
        Assert.Equal(2, il.Count);
        Assert.Contains(il, si => si.P.Equals(new Vector(5, 5, 0)) && si.SurfNormal.Z < 0);
        Assert.Contains(il, si => si.P.Equals(new Vector(5, 5, 10)) && si.SurfNormal.Z > 0);
        Assert.All(il, si => Assert.False(si.OnEdge));
    }
}
