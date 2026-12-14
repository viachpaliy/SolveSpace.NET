using SolveSpace.Geometry;
using SolveSpace.Sketch;
using SolveSpace.Sketch.Solver;

namespace SolveSpace.Tests;

public class SketchTests
{
    private static void Near(double expected, double actual, double tol = 1e-6) =>
        Assert.True(Math.Abs(expected - actual) <= tol, $"expected {expected}, got {actual}");

    private static void AddSquare(SEdgeList el, double x0, double y0, double s)
    {
        el.AddEdge(new(x0, y0, 0), new(x0 + s, y0, 0));
        el.AddEdge(new(x0 + s, y0, 0), new(x0 + s, y0 + s, 0));
        el.AddEdge(new(x0 + s, y0 + s, 0), new(x0, y0 + s, 0));
        el.AddEdge(new(x0, y0 + s, 0), new(x0, y0, 0));
    }

    private static List<SBezier> Square(double x0, double y0, double s) => new()
    {
        SBezier.From(new Vector(x0, y0, 0), new Vector(x0 + s, y0, 0)),
        SBezier.From(new Vector(x0 + s, y0, 0), new Vector(x0 + s, y0 + s, 0)),
        SBezier.From(new Vector(x0 + s, y0 + s, 0), new Vector(x0, y0 + s, 0)),
        SBezier.From(new Vector(x0, y0 + s, 0), new Vector(x0, y0, 0)),
    };

    [Fact]
    public void AssemblePolygonFromShuffledEdges()
    {
        var el = new SEdgeList();
        el.AddEdge(new(10, 10, 0), new(10, 0, 0)); // backwards
        el.AddEdge(new(0, 0, 0), new(10, 0, 0));
        el.AddEdge(new(0, 10, 0), new(0, 0, 0));
        el.AddEdge(new(10, 10, 0), new(0, 10, 0));

        var poly = new SPolygon();
        Assert.True(el.AssemblePolygon(poly, out _));
        Assert.Single(poly.L);
        Assert.Equal(5, poly.L[0].Count);

        var open = new SEdgeList();
        open.AddEdge(new(0, 0, 0), new(1, 0, 0));
        open.AddEdge(new(1, 0, 0), new(1, 1, 0));
        Assert.False(open.AssemblePolygon(new SPolygon(), out SEdge? err));
        Assert.NotNull(err);
    }

    [Fact]
    public void PolygonWithHole()
    {
        var el = new SEdgeList();
        AddSquare(el, 0, 0, 10);
        AddSquare(el, 4, 4, 2); // same direction as outer; FixContourDirections must flip it
        var poly = new SPolygon();
        Assert.True(el.AssemblePolygon(poly));
        poly.Normal = Vector.UnitZ;
        poly.FixContourDirections();

        Near(96, poly.SignedArea());
        Assert.True(poly.ContainsPoint(new(1, 1, 0)));
        Assert.False(poly.ContainsPoint(new(5, 5, 0)));
        Assert.False(poly.ContainsPoint(new(11, 5, 0)));
        Assert.Equal(1, poly.L[1].TimesEnclosed);
        Assert.False(poly.SelfIntersecting());
    }

    [Fact]
    public void BowtieSelfIntersects()
    {
        var poly = new SPolygon();
        SContour c = poly.AddEmptyContour();
        foreach (var (x, y) in new[] { (0.0, 0.0), (2.0, 2.0), (2.0, 0.0), (0.0, 2.0), (0.0, 0.0) })
            c.AddPoint(new(x, y, 0));
        Assert.True(poly.SelfIntersecting(out Vector at));
        Assert.True(at.Equals(new Vector(1, 1, 0)), at.ToString());
    }

    [Fact]
    public void CullAndMerge()
    {
        var el = new SEdgeList();
        el.AddEdge(new(0, 0, 0), new(1, 0, 0));
        el.AddEdge(new(1, 0, 0), new(0, 0, 0));
        el.AddEdge(new(2, 0, 0), new(3, 0, 0));
        el.CullExtraneousEdges();
        Assert.Single(el.L);

        var col = new SEdgeList();
        col.AddEdge(new(1, 0, 0), new(2, 0, 0));
        col.AddEdge(new(0, 0, 0), new(1, 0, 0));
        col.MergeCollinearSegments(Vector.Zero, Vector.UnitX);
        Assert.Single(col.L);
        Assert.True(col.L[0].A.Equals(Vector.Zero) && col.L[0].B.Equals(new Vector(2, 0, 0)));
    }

    [Fact]
    public void OffsetSquare()
    {
        var poly = new SPolygon();
        SContour c = poly.AddEmptyContour();
        // Clockwise about +z, i.e. counter-clockwise about (0, 0, -1) as OffsetInto expects.
        foreach (var (x, y) in new[] { (0.0, 0.0), (0.0, 10.0), (10.0, 10.0), (10.0, 0.0), (0.0, 0.0) })
            c.AddPoint(new(x, y, 0));
        SPolygon off = poly.Offset(1);
        off.Normal = Vector.UnitZ;
        // Inside corners are mitered, so the offset square is 8x8 (or 12x12 outwards).
        double area = Math.Abs(off.SignedArea());
        Assert.True(Math.Abs(area - 64) < 1e-6 || area > 140, $"area {area}");
    }

    [Fact]
    public void LoopsFromCurvesInAnyOrder()
    {
        var curves = Square(0, 0, 10);
        curves[1].Reverse();
        (curves[0], curves[2]) = (curves[2], curves[0]);
        curves.AddRange(SBezier.CircleArcs(new Vector(5, 5, 0), Vector.UnitZ, new Vector(7, 5, 0), 2 * Math.PI));

        var sbl = new SBezierList(curves);
        var poly = new SPolygon();
        SBezierLoopSet sbls = SBezierLoopSet.From(sbl, poly, 0.01, out bool closed, out _);
        Assert.True(closed);
        Assert.Equal(2, sbls.L.Count);
        Assert.All(sbls.L, l => Assert.True(l.IsClosed()));
        Assert.Empty(sbl.L);
    }

    [Fact]
    public void FindOuterFaces()
    {
        var curves = new List<SBezier>();
        curves.AddRange(Square(0, 0, 10));
        curves.AddRange(Square(3, 3, 4));   // a hole in the first
        curves.AddRange(Square(20, 0, 5));  // a separate face
        var sbl = new SBezierList(curves);

        var faces = new SBezierLoopSetSet();
        faces.FindOuterFacesFrom(sbl, 0.01, out bool closed, out _, out bool coplanar, out _);
        Assert.True(closed);
        Assert.True(coplanar);
        Assert.Equal(2, faces.L.Count);
        Assert.Contains(faces.L, f => f.L.Count == 2);
        Assert.Contains(faces.L, f => f.L.Count == 1);

        var withHole = faces.L.Single(f => f.L.Count == 2);
        SPolygon p = withHole.MakePwl();
        p.Normal = withHole.Normal;
        Near(100 - 16, Math.Abs(p.SignedArea()));
    }

    [Fact]
    public void NonCoplanarCurvesAreRejected()
    {
        var sbl = new SBezierList(new[]
        {
            SBezier.From(new Vector(0, 0, 0), new Vector(1, 0, 0)),
            SBezier.From(new Vector(1, 0, 0), new Vector(1, 1, 0)),
            SBezier.From(new Vector(1, 1, 0), new Vector(0, 0, 1)),
        });
        var faces = new SBezierLoopSetSet();
        faces.FindOuterFacesFrom(sbl, 0.01, out _, out _, out bool coplanar, out Vector at);
        Assert.False(coplanar);
        // The plane is found through the farthest points, which here include (0, 0, 1), so
        // the point reported off it is (1, 0, 0).
        Assert.True(at.Equals(new Vector(1, 0, 0)), at.ToString());
    }

    // ---- Solver --------------------------------------------------------------------------

    [Fact]
    public void ExpressionDerivatives()
    {
        var x = new Param(3, "x");
        var y = new Param(2, "y");
        Expr f = (Expr.From(x) * y + Expr.From(x).Square()).Sqrt();   // sqrt(x*y + x^2)
        Near(Math.Sqrt(15), f.Eval());
        // df/dx = (y + 2x) / (2 sqrt(xy + x^2))
        Near((2 + 6) / (2 * Math.Sqrt(15)), f.PartialWrt(x).Eval());
        Near(3 / (2 * Math.Sqrt(15)), f.PartialWrt(y).Eval());
        Near(Math.Cos(3), Expr.From(x).Sin().PartialWrt(x).Eval());
        Assert.True((Expr.From(x) * 0.0 + 1.0).FoldConstants().Operation == Expr.Op.Constant);
    }

    [Fact]
    public void RightTriangle345()
    {
        var sk = new Sketch2D();
        SketchPoint a = sk.AddPoint(0, 0), b = sk.AddPoint(3.5, 0.3), c = sk.AddPoint(0.2, 3.7);
        a.Fixed = true;
        SketchLine ab = sk.AddLine(a, b), bc = sk.AddLine(b, c), ca = sk.AddLine(c, a);
        sk.Horizontal(ab);
        sk.Length(ab, 3);
        sk.Length(ca, 4);
        sk.Length(bc, 5);

        SolveReport r = sk.Solve();
        Assert.Equal(SolveResult.Okay, r.Result);
        Near(3, ab.Length);
        Near(4, ca.Length);
        Near(5, bc.Length);
        // 3-4-5 is a right triangle: c is straight above a.
        Near(0, c.Value.X);
        Near(0, r.Dof);
    }

    [Fact]
    public void DegreesOfFreedom()
    {
        var sk = new Sketch2D();
        SketchLine l = sk.AddLine(0, 0, 5, 1);
        SolveReport r = sk.Solve();
        Assert.Equal(SolveResult.Okay, r.Result);
        Assert.Equal(4, r.Dof);

        sk.Horizontal(l);
        sk.Length(l, 10);
        l.A.Fixed = true;
        r = sk.Solve();
        Assert.Equal(SolveResult.Okay, r.Result);
        Assert.Equal(0, r.Dof);
        Near(10, l.Length);
        Near(l.A.Value.Y, l.B.Value.Y);
    }

    [Fact]
    public void RedundantConstraintsAreReported()
    {
        var sk = new Sketch2D();
        SketchLine l = sk.AddLine(0, 0, 5, 0.5);
        l.A.Fixed = true;
        SketchConstraint h = sk.Horizontal(l);
        sk.Length(l, 5);
        // A second, consistent but redundant horizontal constraint (as an angle to a
        // horizontal reference line).
        SketchLine reference = sk.AddLine(0, -1, 1, -1);
        reference.A.Fixed = reference.B.Fixed = true;
        SketchConstraint par = sk.Parallel(l, reference);

        SolveReport r = sk.Solve();
        Assert.Equal(SolveResult.RedundantOkay, r.Result);
        Assert.Contains(h, r.Bad);
        Assert.Contains(par, r.Bad);
    }

    [Fact]
    public void InconsistentConstraintsDoNotConverge()
    {
        var sk = new Sketch2D();
        SketchLine l = sk.AddLine(0, 0, 5, 0);
        l.A.Fixed = true;
        sk.Horizontal(l);
        SketchConstraint d1 = sk.Length(l, 5);
        SketchConstraint d2 = sk.Length(l, 7);
        SolveReport r = sk.Solve();
        Assert.False(r.Ok);
        Assert.True(r.Bad.Contains(d1) || r.Bad.Contains(d2));
    }

    [Fact]
    public void RectangleWithParallelPerpendicularAndEqual()
    {
        var sk = new Sketch2D();
        SketchPoint p0 = sk.AddPoint(0, 0), p1 = sk.AddPoint(9, 1), p2 = sk.AddPoint(8, 6), p3 = sk.AddPoint(-1, 5);
        p0.Fixed = true;
        SketchLine a = sk.AddLine(p0, p1), b = sk.AddLine(p1, p2), c = sk.AddLine(p2, p3), d = sk.AddLine(p3, p0);
        sk.Horizontal(a);
        sk.Parallel(a, c);
        sk.Perpendicular(a, b);
        sk.Parallel(b, d);
        sk.Length(a, 8);
        sk.EqualLength(a, b);

        SolveReport r = sk.Solve();
        Assert.True(r.Ok, r.ToString());
        Near(8, a.Length);
        Near(8, b.Length);
        Near(8, c.Length);
        Near(8, d.Length);
        Near(0, p1.Value.Y);
    }

    [Fact]
    public void AngleConstraint()
    {
        var sk = new Sketch2D();
        SketchLine h = sk.AddLine(0, 0, 10, 0);
        h.A.Fixed = h.B.Fixed = true;
        SketchLine l = sk.AddLine(sk.AddPoint(0, 0), sk.AddPoint(5, 5));
        l.A.Fixed = true;
        sk.Angle(h, l, 30);
        sk.Length(l, 4);
        Assert.True(sk.Solve().Ok);
        Near(4 * Math.Cos(Math.PI / 6), l.B.Value.X);
        Near(4 * Math.Sin(Math.PI / 6), l.B.Value.Y);
    }

    [Fact]
    public void CoincidentIsSolvedBySubstitution()
    {
        var sk = new Sketch2D();
        SketchLine l1 = sk.AddLine(0, 0, 4, 0.2);
        SketchLine l2 = sk.AddLine(4.3, 0.1, 4.5, 3);
        l1.A.Fixed = true;
        sk.Coincident(l1.B, l2.A);
        sk.Horizontal(l1);
        sk.Vertical(l2);
        sk.Length(l1, 4);
        sk.Length(l2, 3);
        SolveReport r = sk.Solve();
        Assert.Equal(SolveResult.Okay, r.Result);
        Assert.Equal(0, r.Dof);
        Assert.True(l1.B.Value.Equals(l2.A.Value));
        Assert.True(l2.B.Value.Equals(new Point2d(4, 3)), l2.B.ToString());
    }

    [Fact]
    public void CircleAndArcConstraints()
    {
        var sk = new Sketch2D();
        SketchPoint center = sk.AddPoint(0.1, -0.1);
        center.Fixed = true;
        SketchCircle circle = sk.AddCircle(center, 2);
        sk.Diameter(circle, 6);
        SketchPoint p = sk.AddPoint(1, 1);
        sk.PointOnCircle(p, circle);
        sk.SymmetricHorizontal(p, sk.AddPoint(-1, 1));

        SketchArc arc = sk.AddArc(sk.AddPoint(10, 0), sk.AddPoint(12, 0), sk.AddPoint(10, 2.5));
        arc.Center.Fixed = true;
        arc.Start.Fixed = true;

        Assert.True(sk.Solve().Ok);
        Near(3, circle.Radius.Value);
        Near(3, p.Value.DistanceTo(center.Value));
        Near(arc.Radius, arc.End.Value.DistanceTo(arc.Center.Value));
    }

    [Fact]
    public void TangentLineToArc()
    {
        var sk = new Sketch2D();
        SketchArc arc = sk.AddArc(sk.AddPoint(0, 0), sk.AddPoint(5, 0), sk.AddPoint(0, 5));
        arc.Center.Fixed = arc.Start.Fixed = true;
        SketchLine line = sk.AddLine(sk.AddPoint(5.2, 0.1), sk.AddPoint(5.5, 4));
        sk.Coincident(line.A, arc.Start);
        sk.Tangent(arc, line, atStart: true);
        sk.Length(line, 4);
        Assert.True(sk.Solve().Ok);
        // The tangent at (5, 0) of a circle about the origin is vertical.
        Near(5, line.B.Value.X);
        Near(4, Math.Abs(line.B.Value.Y));
    }

    [Fact]
    public void SketchToBezierLoops()
    {
        var sk = new Sketch2D();
        SketchPoint p0 = sk.AddPoint(0, 0), p1 = sk.AddPoint(10, 0), p2 = sk.AddPoint(10, 10), p3 = sk.AddPoint(0, 10);
        sk.AddLine(p0, p1);
        sk.AddLine(p1, p2);
        sk.AddLine(p2, p3);
        sk.AddLine(p3, p0);
        sk.AddCircle(sk.AddPoint(5, 5), 2);
        SBezierList curves = sk.ToBeziers();
        Assert.Equal(8, curves.Count);

        var faces = new SBezierLoopSetSet();
        faces.FindOuterFacesFrom(curves, 0.001, out bool closed, out _, out _, out _);
        Assert.True(closed);
        Assert.Single(faces.L);
        SPolygon poly = faces.L[0].MakePwl(0.001);
        poly.Normal = Vector.UnitZ;
        Near(100 - Math.PI * 4, Math.Abs(poly.SignedArea()), 0.01);
    }
}
