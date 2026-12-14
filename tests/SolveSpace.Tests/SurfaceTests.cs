using SolveSpace.Geometry;
using SolveSpace.Sketch;
using SolveSpace.Sketch.Solver;
using SolveSpace.Surfaces;

namespace SolveSpace.Tests;

public class SurfaceTests
{
    private static void Near(double expected, double actual, double tol = 1e-6) =>
        Assert.True(Math.Abs(expected - actual) <= tol, $"expected {expected}, got {actual}");

    private static SBezierList Rectangle(double x0, double y0, double w, double h) => new(new[]
    {
        SBezier.From(new Vector(x0, y0, 0), new Vector(x0 + w, y0, 0)),
        SBezier.From(new Vector(x0 + w, y0, 0), new Vector(x0 + w, y0 + h, 0)),
        SBezier.From(new Vector(x0 + w, y0 + h, 0), new Vector(x0, y0 + h, 0)),
        SBezier.From(new Vector(x0, y0 + h, 0), new Vector(x0, y0, 0)),
    });

    private static SBezierList Circle(Vector center, double r) =>
        new(SBezier.CircleArcs(center, Vector.UnitZ, center.Plus(new Vector(r, 0, 0)), 2 * Math.PI));

    [Fact]
    public void PlaneEvaluationAndProjection()
    {
        SSurface plane = SSurface.FromPlane(new Vector(1, 2, 3), new Vector(4, 0, 0), new Vector(0, 5, 0));
        Vector p = plane.PointAt(0.25, 0.5);
        Assert.True(p.Equals(new Vector(1 + 2, 2 + 1.25, 3)), p.ToString());
        Point2d uv = plane.ClosestPointTo(p.Plus(new Vector(0, 0, 7)));
        Near(0.25, uv.X);
        Near(0.5, uv.Y);
        Near(0, plane.DepartureFromCoplanar());
        Assert.True(plane.CoincidentWithPlane(Vector.UnitZ, 3));
    }

    [Fact]
    public void CylinderFromExtrudedArc()
    {
        SBezier arc = SBezier.ArcFrom(Vector.Zero, Vector.UnitZ, new Vector(2, 0, 0), Math.PI / 2);
        SSurface cyl = SSurface.FromExtrusionOf(arc, Vector.Zero, new Vector(0, 0, 5));

        for (int i = 0; i <= 4; i++)
        {
            for (int j = 0; j <= 4; j++)
            {
                Vector p = cyl.PointAt(i / 4.0, j / 4.0);
                Near(2, Math.Sqrt(p.X * p.X + p.Y * p.Y), 1e-12);
                Near(5 * j / 4.0, p.Z, 1e-12);
            }
        }
        Assert.True(cyl.IsCylinder(out Vector axis, out Vector center, out double r, out _, out _));
        Near(2, r);
        Assert.True(axis.WithMagnitude(1).Equals(Vector.UnitZ));
        Assert.True(center.Equals(Vector.Zero));

        // Newton projection onto the surface.
        Vector target = cyl.PointAt(0.3, 0.7);
        cyl.ClosestPointTo(target.Plus(new Vector(0.5, 0.5, 0)), out double u, out double v);
        Vector q = cyl.PointAt(u, v);
        Near(2, Math.Sqrt(q.X * q.X + q.Y * q.Y), 1e-9);
        cyl.ClosestPointTo(target, out u, out v);
        Near(0.3, u, 1e-6);
        Near(0.7, v, 1e-6);
    }

    [Fact]
    public void SphereFromRevolvedArcHasCurvatureOneOverR()
    {
        double r = 3;
        // A quarter circle in the xz plane, from the equator to the pole, revolved about z.
        SBezier profile = SBezier.ArcFrom(Vector.Zero, Vector.UnitY.Negated(), new Vector(r, 0, 0), Math.PI / 2);
        Assert.True(profile.Finish().Equals(new Vector(0, 0, r)), profile.Finish().ToString());
        SSurface patch = SSurface.FromRevolutionOf(profile, Vector.Zero, Vector.UnitZ, 0, Math.PI / 2);

        for (int i = 0; i <= 5; i++)
            for (int j = 0; j <= 5; j++)
                Near(r, patch.PointAt(i / 5.0, j / 5.0).Magnitude(), 1e-12);

        Vector n = patch.NormalAt(0.4, 0.6).WithMagnitude(1);
        Vector e1 = n.Normal(0), e2 = n.Cross(e1);
        var (h11, h12, h22) = patch.CurvatureFormAt(0.4, 0.6, e1, e2);
        Near(1 / r, Math.Abs(h11), 1e-9);
        Near(1 / r, Math.Abs(h22), 1e-9);
        Near(0, h12, 1e-9);
    }

    [Fact]
    public void SplitInHalfPreservesSurface()
    {
        SBezier profile = SBezier.From(new Vector(1, 0, 0), new Vector(2, 0, 1), new Vector(1.5, 0, 2), new Vector(1, 0, 3));
        SSurface s = SSurface.FromRevolutionOf(profile, Vector.Zero, Vector.UnitZ, 0, 1.2);
        var (a, b) = s.SplitInHalf(byU: true);
        Assert.True(s.PointAt(0.25, 0.3).Equals(a.PointAt(0.5, 0.3), 1e-9));
        Assert.True(s.PointAt(0.75, 0.9).Equals(b.PointAt(0.5, 0.9), 1e-9));
        var (c, d) = s.SplitInHalf(byU: false);
        Assert.True(s.PointAt(0.6, 0.2).Equals(c.PointAt(0.6, 0.4), 1e-9));
        Assert.True(s.PointAt(0.6, 0.8).Equals(d.PointAt(0.6, 0.6), 1e-9));
    }

    [Fact]
    public void LineIntersectsCylinderPatch()
    {
        SBezier arc = SBezier.ArcFrom(Vector.Zero, Vector.UnitZ, new Vector(2, 0, 0), Math.PI / 2);
        SSurface cyl = SSurface.FromExtrusionOf(arc, Vector.Zero, new Vector(0, 0, 5));
        // A line along y = x at height 1 meets the quarter cylinder once, at 45 degrees.
        List<Point2d> hits = cyl.AllPointsIntersectingUntrimmed(new Vector(0, 0, 1), new Vector(3, 3, 1));
        Assert.Single(hits);
        Vector p = cyl.PointAt(hits[0]);
        Assert.True(p.Equals(new Vector(Math.Sqrt(2), Math.Sqrt(2), 1), 1e-6), p.ToString());

        Assert.Empty(cyl.AllPointsIntersectingUntrimmed(new Vector(0, 0, 10), new Vector(3, 3, 10), asSegment: true));
    }

    [Fact]
    public void PointOnThreeSurfaces()
    {
        SSurface sx = SSurface.FromPlane(new Vector(1, -5, -5), new Vector(0, 10, 0), new Vector(0, 0, 10));
        SSurface sy = SSurface.FromPlane(new Vector(-5, 2, -5), new Vector(10, 0, 0), new Vector(0, 0, 10));
        SSurface sz = SSurface.FromPlane(new Vector(-5, -5, 3), new Vector(10, 0, 0), new Vector(0, 10, 0));
        double u = 0.5, v = 0.5;
        Assert.True(sx.PointOnSurfaces(sy, sz, ref u, ref v));
        Assert.True(sx.PointAt(u, v).Equals(new Vector(1, 2, 3)));
    }

    [Fact]
    public void TriangulateSquareWithHole()
    {
        var poly = new SPolygon { Normal = Vector.UnitZ };
        SContour outer = poly.AddEmptyContour();
        foreach (var (x, y) in new[] { (0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0), (0.0, 0.0) })
            outer.AddPoint(new(x, y, 0));
        SContour hole = poly.AddEmptyContour();
        foreach (var (x, y) in new[] { (3.0, 3.0), (7.0, 3.0), (7.0, 7.0), (3.0, 7.0), (3.0, 3.0) })
            hole.AddPoint(new(x, y, 0));

        var m = new SMesh();
        Assert.True(poly.TriangulateInto(m));
        Near(100 - 16, m.CalculateSurfaceArea(), 1e-9);
        foreach (STriangle t in m.L)
        {
            Vector c = t.A.Plus(t.B).Plus(t.C).ScaledBy(1.0 / 3);
            Assert.False(c.X > 3 && c.X < 7 && c.Y > 3 && c.Y < 7, "triangle inside the hole");
        }
    }

    [Fact]
    public void TriangulateConcavePolygon()
    {
        // An L shape, in a tilted plane.
        Quaternion q = Quaternion.From(new Vector(1, 2, 0.5), 0.8);
        var poly = new SPolygon();
        SContour c = poly.AddEmptyContour();
        foreach (var (x, y) in new[] { (0.0, 0.0), (4.0, 0.0), (4.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0), (0.0, 0.0) })
            c.AddPoint(q.Rotate(new Vector(x, y, 0)));
        var m = new SMesh();
        Assert.True(poly.TriangulateInto(m));
        Near(4 + 2, m.CalculateSurfaceArea(), 1e-9);
        Assert.Equal(4, m.Count);
    }

    [Fact]
    public void ExtrudedBoxIsWatertight()
    {
        Solid box = SolidBuilder.Extrude(Rectangle(0, 0, 10, 4), Vector.Zero, new Vector(0, 0, 5));
        Assert.Equal(0, box.Mesh.CountNakedEdges());
        Near(200, box.Volume, 1e-9);
        Near(200, box.Mesh.CalculateVolume(), 1e-9);
        Near(2 * 40 + 2 * 50 + 2 * 20, box.SurfaceArea, 1e-9);
        Vector com = box.Mesh.GetCenterOfMass();
        Assert.True(com.Equals(new Vector(5, 2, 2.5)), com.ToString());
        Assert.Equal(4, box.Surfaces.Count);
    }

    [Fact]
    public void ExtrusionWorksForEitherLoopDirectionAndDirection()
    {
        SBezierList rect = Rectangle(0, 0, 2, 3);
        foreach (SBezier b in rect.L) b.Reverse();
        rect.L.Reverse();
        Solid s = SolidBuilder.Extrude(rect, Vector.Zero, new Vector(0, 0, -4));
        Near(24, s.Volume, 1e-9);
        Assert.Equal(0, s.Mesh.CountNakedEdges());
    }

    [Fact]
    public void ExtrudedTubeVolume()
    {
        double chordTol = 0.001;
        var curves = Circle(Vector.Zero, 5);
        curves.L.AddRange(Circle(Vector.Zero, 2).L);
        Solid tube = SolidBuilder.Extrude(curves, Vector.Zero, new Vector(0, 0, 10), chordTol);
        Assert.Equal(0, tube.Mesh.CountNakedEdges());
        double exact = Math.PI * (25 - 4) * 10;
        Assert.True(Math.Abs(tube.Volume - exact) / exact < 1e-3, $"{tube.Volume} vs {exact}");
        // Every side surface is an exact cylinder.
        Assert.All(tube.Surfaces, f => Assert.True(f.Surface.IsCylinder(out _, out _, out _, out _, out _)));
    }

    [Fact]
    public void RevolvedRectangleMatchesPappus()
    {
        // A 2 x 1 rectangle in the xz plane, 3 to 5 from the z axis, revolved fully: a ring.
        var curves = new SBezierList(new[]
        {
            SBezier.From(new Vector(3, 0, 0), new Vector(5, 0, 0)),
            SBezier.From(new Vector(5, 0, 0), new Vector(5, 0, 1)),
            SBezier.From(new Vector(5, 0, 1), new Vector(3, 0, 1)),
            SBezier.From(new Vector(3, 0, 1), new Vector(3, 0, 0)),
        });
        Solid ring = SolidBuilder.Revolve(curves, Vector.Zero, Vector.UnitZ, 2 * Math.PI, 0.001);
        Assert.Equal(0, ring.Mesh.CountNakedEdges());
        double exact = Math.PI * (25 - 9) * 1;
        Assert.True(Math.Abs(ring.Volume - exact) / exact < 1e-3, $"{ring.Volume} vs {exact}");
        Assert.Equal(16, ring.Surfaces.Count); // 4 curves x 4 quarter turns
    }

    [Fact]
    public void PartialRevolutionIsClosed()
    {
        var curves = new SBezierList(Circle(new Vector(4, 0, 0), 1).L.Select(b => b.TransformedBy(
            Vector.Zero, Quaternion.From(Vector.UnitX, Math.PI / 2), 1)));
        // That is a circle of radius 1 about (4, 0, 0) in the xz plane.
        Solid s = SolidBuilder.Revolve(curves, Vector.Zero, Vector.UnitZ, Math.PI / 3, 0.001);
        Assert.Equal(0, s.Mesh.CountNakedEdges());
        double exact = Math.PI * 1 * 1 * (4 * Math.PI / 3); // area * distance travelled by centroid
        Assert.True(Math.Abs(s.Volume - exact) / exact < 2e-3, $"{s.Volume} vs {exact}");
    }

    [Fact]
    public void SphereByRevolvingSemicircle()
    {
        var curves = new SBezierList();
        // Semicircle from the south pole to the north pole through +x, closed by the axis.
        curves.L.AddRange(SBezier.CircleArcs(Vector.Zero, Vector.UnitY.Negated(), new Vector(0, 0, -2), Math.PI));
        curves.L.Add(SBezier.From(new Vector(0, 0, 2), new Vector(0, 0, -2)));
        // Snap the arc end exactly onto the axis line's start.
        curves.L[1].Ctrl[2] = new Vector(0, 0, 2);
        Solid sphere = SolidBuilder.Revolve(curves, Vector.Zero, Vector.UnitZ, 2 * Math.PI, 0.001);
        double exact = 4.0 / 3 * Math.PI * 8;
        Assert.True(Math.Abs(sphere.Volume - exact) / exact < 2e-3, $"{sphere.Volume} vs {exact}");
        Assert.Equal(0, sphere.Mesh.CountNakedEdges());
    }

    [Fact]
    public void TrimmedCylinderTessellation()
    {
        SBezier arc = SBezier.ArcFrom(Vector.Zero, Vector.UnitZ, new Vector(2, 0, 0), Math.PI / 2);
        SSurface cyl = SSurface.FromExtrusionOf(arc, Vector.Zero, new Vector(0, 0, 4));
        // Trim to the middle half of the patch in uv. As in SolveSpace, the trim edges are
        // piecewise linear approximations of the trim curves, so the edges that run around
        // the arc are finely divided.
        var uv = new SPolygon();
        SContour c = uv.AddEmptyContour();
        const int n = 16;
        for (int i = 0; i <= n; i++) c.AddPoint(new(i / (double)n, 0.25, 0));
        for (int i = 0; i <= n; i++) c.AddPoint(new(1 - i / (double)n, 0.75, 0));
        c.AddPoint(new(0, 0.25, 0));
        SMesh m = SolidBuilder.TessellateTrimmed(cyl, uv);
        Assert.True(m.Count > 0);
        double exact = 2 * Math.PI / 4 * 2 * 2; // quarter circumference x height 2
        Assert.True(Math.Abs(m.CalculateSurfaceArea() - exact) / exact < 1e-2, $"{m.CalculateSurfaceArea()} vs {exact}");
        foreach (STriangle t in m.L)
        {
            Assert.InRange(t.A.Z, 1 - 1e-9, 3 + 1e-9);
        }
    }

    [Fact]
    public void SketchSolveThenExtrude()
    {
        // A sketch drawn roughly, made exact by the solver, then extruded.
        var sk = new Sketch2D();
        SketchPoint p0 = sk.AddPoint(0, 0), p1 = sk.AddPoint(9.7, 0.4), p2 = sk.AddPoint(10.3, 5.2), p3 = sk.AddPoint(0.2, 4.6);
        p0.Fixed = true;
        SketchLine a = sk.AddLine(p0, p1), b = sk.AddLine(p1, p2), c = sk.AddLine(p2, p3), d = sk.AddLine(p3, p0);
        sk.Horizontal(a);
        sk.Horizontal(c);
        sk.Vertical(b);
        sk.Vertical(d);
        sk.Length(a, 10);
        sk.Length(b, 5);
        SketchCircle hole = sk.AddCircle(sk.AddPoint(5.2, 2.4), 1.3);
        sk.Diameter(hole, 2);
        sk.AtMidpoint(hole.Center, sk.AddLine(p0, p2, construction: true));
        SolveReport r = sk.Solve();
        Assert.True(r.Ok, r.ToString());
        Assert.Equal(0, r.Dof);

        Solid plate = SolidBuilder.Extrude(sk.ToBeziers(), Vector.Zero, new Vector(0, 0, 2), 0.001);
        double exact = (50 - Math.PI) * 2;
        Assert.True(Math.Abs(plate.Volume - exact) / exact < 1e-3, $"{plate.Volume} vs {exact}");
        Assert.Equal(0, plate.Mesh.CountNakedEdges());

        using var sw = new StringWriter();
        plate.Mesh.WriteStl(sw);
        Assert.StartsWith("solid", sw.ToString());
    }
}
