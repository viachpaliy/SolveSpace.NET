using SolveSpace.Geometry;

namespace SolveSpace.Tests;

public class GeometryTests
{
    private static void Near(double expected, double actual, double tol = 1e-9) =>
        Assert.True(Math.Abs(expected - actual) <= tol, $"expected {expected}, got {actual}");

    private static void Near(Vector expected, Vector actual, double tol = 1e-9) =>
        Assert.True(expected.Equals(actual, tol), $"expected {expected}, got {actual}");

    [Fact]
    public void CrossAndDot()
    {
        Near(Vector.UnitZ, Vector.UnitX.Cross(Vector.UnitY));
        Near(0, new Vector(1, 2, 3).Cross(new Vector(4, 5, 6)).Dot(new Vector(1, 2, 3)));
        Near(Math.Sqrt(14), new Vector(1, 2, 3).Magnitude());
    }

    [Theory]
    [InlineData(0, 0, 1)]
    [InlineData(1, 2, 3)]
    [InlineData(-5, 0.1, 0)]
    public void NormalsAreOrthonormal(double x, double y, double z)
    {
        var n = new Vector(x, y, z);
        Vector u = n.Normal(0), v = n.Normal(1);
        Near(1, u.Magnitude());
        Near(1, v.Magnitude());
        Near(0, u.Dot(n));
        Near(0, v.Dot(n));
        Near(0, u.Dot(v));
    }

    [Fact]
    public void QuaternionRotationMatchesRodrigues()
    {
        Vector axis = new Vector(1, 1, 0.5).WithMagnitude(1);
        double theta = 0.7;
        var p = new Vector(3, -1, 2);
        Near(p.RotatedAbout(axis, theta), Quaternion.From(axis, theta).Rotate(p));

        Quaternion q = Quaternion.From(axis, theta);
        Quaternion back = Quaternion.From(q.RotationU(), q.RotationV());
        Near(q.Rotate(p), back.Rotate(p));
        Near(p, q.Inverse().Rotate(q.Rotate(p)));
        Near(q.Rotate(q.Rotate(p)), q.Times(q).Rotate(p));
    }

    [Fact]
    public void LineAndPlaneIntersections()
    {
        Vector pi = Vector.AtIntersectionOfLines(new(0, 0, 0), new(2, 2, 0), new(0, 2, 0), new(2, 0, 0),
                                                 out bool skew, out double ta, out double tb);
        Assert.False(skew);
        Near(new Vector(1, 1, 0), pi);
        Near(0.5, ta);
        Near(0.5, tb);

        Vector.AtIntersectionOfLines(new(0, 0, 0), new(1, 0, 0), new(0, 0, 1), new(0, 1, 1),
                                     out bool skew2, out _, out _);
        Assert.True(skew2);

        Vector p3 = Vector.AtIntersectionOfPlanes(Vector.UnitX, 1, Vector.UnitY, 2, Vector.UnitZ, 3, out bool par);
        Assert.False(par);
        Near(new Vector(1, 2, 3), p3);
    }

    [Fact]
    public void EdgeCrossing()
    {
        var e = new SEdge(new(0, 0, 0), new(2, 2, 0));
        Assert.True(e.EdgeCrosses(new(0, 2, 0), new(2, 0, 0), out Vector pi));
        Near(new Vector(1, 1, 0), pi);
        // Sharing an endpoint is not a crossing.
        Assert.False(e.EdgeCrosses(new(2, 2, 0), new(3, 0, 0)));
        // Overlapping collinear edges are.
        Assert.True(e.EdgeCrosses(new(1, 1, 0), new(3, 3, 0)));
    }

    [Fact]
    public void TriangleRaytrace()
    {
        // As in SolveSpace, only triangles whose normal points along the ray are hit (the
        // ray comes from the eye, behind the screen); the others are culled.
        var tr = new STriangle(new(0, 0, 0), new(1, 0, 0), new(0, 1, 0));
        Assert.False(tr.Raytrace(new(0.2, 0.2, -1), Vector.UnitZ.Negated(), out _, out _));
        Assert.True(tr.Raytrace(new(0.2, 0.2, -1), Vector.UnitZ, out double t, out Vector at));
        Near(1, t);
        Near(new Vector(0.2, 0.2, 0), at);
        Assert.False(tr.Raytrace(new(2, 2, -1), Vector.UnitZ, out _, out _));
        Near(0.5, tr.Area());
    }

    [Fact]
    public void ArcIsExactCircle()
    {
        SBezier arc = SBezier.ArcFrom(Vector.Zero, Vector.UnitZ, new Vector(5, 0, 0), Math.PI / 2);
        for (int i = 0; i <= 10; i++)
        {
            Near(5, arc.PointAt(i / 10.0).Magnitude(), 1e-12);
        }
        Near(new Vector(0, 5, 0), arc.Finish());
        Assert.True(arc.IsCircle(Vector.UnitZ, out Vector c, out double r));
        Near(Vector.Zero, c);
        Near(5, r);
        Assert.True(arc.IsRational());
    }

    [Fact]
    public void SplitPreservesCurve()
    {
        SBezier cubic = SBezier.From(new Vector(0, 0, 0), new Vector(1, 3, 0), new Vector(3, -1, 1), new Vector(4, 2, 0));
        var (a, b) = cubic.SplitAt(0.3);
        Near(cubic.PointAt(0.15), a.PointAt(0.5));
        Near(cubic.PointAt(0.3 + 0.7 * 0.25), b.PointAt(0.25));

        SBezier arc = SBezier.ArcFrom(Vector.Zero, Vector.UnitZ, new Vector(1, 0, 0), 2.0);
        var (a2, b2) = arc.SplitAt(0.5);
        Near(1, a2.PointAt(0.3).Magnitude());
        Near(1, b2.PointAt(0.7).Magnitude());
    }

    [Fact]
    public void ClosestPointOnCurve()
    {
        SBezier arc = SBezier.ArcFrom(Vector.Zero, Vector.UnitZ, new Vector(2, 0, 0), Math.PI / 2);
        Vector target = arc.PointAt(0.37);
        double t = arc.ClosestPointTo(target, true, out bool converged);
        Assert.True(converged);
        Near(0.37, t, 1e-7);
    }

    [Fact]
    public void PiecewiseLinearMeetsChordTolerance()
    {
        double tol = 0.01;
        SBezier arc = SBezier.ArcFrom(Vector.Zero, Vector.UnitZ, new Vector(10, 0, 0), Math.PI / 2);
        List<Vector> pts = arc.MakePwl(tol);
        Near(arc.Start(), pts[0]);
        Near(arc.Finish(), pts[^1], 1e-9);
        for (int i = 1; i < pts.Count; i++)
        {
            Vector mid = pts[i - 1].Plus(pts[i]).ScaledBy(0.5);
            // The test is made at the parameter midpoint, which on a rational arc is not
            // quite the arc midpoint, so allow a little slop.
            Assert.True(10 - mid.Magnitude() < 1.1 * tol, $"sagitta {10 - mid.Magnitude()}");
        }
        Assert.Equal(2, SBezier.From(Vector.Zero, Vector.UnitX).MakePwl().Count);
    }

    [Fact]
    public void LineCircleIntersections()
    {
        var circle = SBezier.CircleArcs(Vector.Zero, Vector.UnitZ, new Vector(3, 0, 0), 2 * Math.PI);
        Assert.Equal(4, circle.Count);
        SBezier line = SBezier.From(new Vector(-5, 1, 0), new Vector(5, 1, 0));
        var hits = circle.SelectMany(a => a.AllIntersectionsWith(line)).ToList();
        Assert.Equal(2, hits.Count);
        foreach (Vector h in hits)
        {
            Near(3, h.Magnitude(), 1e-6);
            Near(1, h.Y, 1e-6);
        }
    }

    [Fact]
    public void Point2dAngles()
    {
        Near(0, new Point2d(1, 0).Angle());
        Near(Math.PI / 2, new Point2d(0, 1).Angle());
        Near(3 * Math.PI / 2, new Point2d(0, -1).Angle());
        Near(1, new Point2d(0, 1).DistanceToLine(new Point2d(-1, 0), new Point2d(2, 0), asSegment: true));
    }
}
