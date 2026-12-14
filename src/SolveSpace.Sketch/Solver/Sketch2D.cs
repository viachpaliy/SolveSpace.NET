using SolveSpace.Geometry;

namespace SolveSpace.Sketch.Solver;

/// <summary>A point in the sketch plane, with unknowns (u, v).</summary>
public sealed class SketchPoint
{
    /// <summary>The unknown u coordinate in the workplane.</summary>
    public Param U { get; }
    /// <summary>The unknown v coordinate in the workplane.</summary>
    public Param V { get; }

    internal SketchPoint(Param u, Param v) { U = u; V = v; }

    /// <summary>The current (u, v) position.</summary>
    public Point2d Value => new(U.Value, V.Value);

    /// <summary>Hold this point where it is.</summary>
    public bool Fixed
    {
        get => U.Known && V.Known;
        set { U.Known = value; V.Known = value; }
    }

    /// <summary>Formats the current position.</summary>
    public override string ToString() => Value.ToString();
}

/// <summary>A line segment between two sketch points.</summary>
public sealed class SketchLine
{
    /// <summary>The start point.</summary>
    public SketchPoint A { get; }
    /// <summary>The end point.</summary>
    public SketchPoint B { get; }
    internal SketchLine(SketchPoint a, SketchPoint b) { A = a; B = b; }
    /// <summary>The current length of the segment.</summary>
    public double Length => A.Value.DistanceTo(B.Value);

    /// <summary>A construction line takes part in constraints but is not part of the
    /// profile (it is left out of <see cref="Sketch2D.ToBeziers()"/>).</summary>
    public bool Construction { get; set; }
}

/// <summary>A full circle with an unknown center and radius.</summary>
public sealed class SketchCircle
{
    /// <summary>The center point.</summary>
    public SketchPoint Center { get; }
    /// <summary>The unknown radius.</summary>
    public Param Radius { get; }
    internal SketchCircle(SketchPoint center, Param radius) { Center = center; Radius = radius; }
}

/// <summary>An arc counter-clockwise from Start to End about Center; the solver keeps Start
/// and End equidistant from Center.</summary>
public sealed class SketchArc
{
    /// <summary>The center point.</summary>
    public SketchPoint Center { get; }
    /// <summary>The start point; the arc runs counter-clockwise from here.</summary>
    public SketchPoint Start { get; }
    /// <summary>The end point.</summary>
    public SketchPoint End { get; }
    internal SketchArc(SketchPoint c, SketchPoint s, SketchPoint e) { Center = c; Start = s; End = e; }
    /// <summary>The current radius, the distance from <see cref="Center"/> to <see cref="Start"/>.</summary>
    public double Radius => Center.Value.DistanceTo(Start.Value);
}

/// <summary>A constraint, as the owner of the equations it generates.</summary>
public sealed class SketchConstraint
{
    /// <summary>The kind of constraint, e.g. <c>"horizontal"</c> or <c>"pt-pt-distance"</c>.</summary>
    public string Kind { get; }
    /// <summary>The equations the constraint added to the system.</summary>
    public IReadOnlyList<Equation> Equations { get; }
    internal SketchConstraint(string kind, IReadOnlyList<Equation> eqs) { Kind = kind; Equations = eqs; }
    /// <summary>Returns <see cref="Kind"/>.</summary>
    public override string ToString() => Kind;
}

/// <summary>
/// A 2D sketch in a workplane: entities whose coordinates are solver parameters, and
/// geometric constraints written as equations (src/constrainteq.cpp, for constraints in a
/// workplane). Call <see cref="Solve"/> to move the geometry to satisfy them.
/// </summary>
public sealed class Sketch2D
{
    /// <summary>The underlying constraint system, holding all parameters and equations.</summary>
    public ConstraintSystem System { get; } = new();

    /// <summary>All points, including the endpoints and centers of other entities.</summary>
    public List<SketchPoint> Points { get; } = new();
    /// <summary>All line segments.</summary>
    public List<SketchLine> Lines { get; } = new();
    /// <summary>All circles.</summary>
    public List<SketchCircle> Circles { get; } = new();
    /// <summary>All arcs.</summary>
    public List<SketchArc> Arcs { get; } = new();
    /// <summary>All constraints.</summary>
    public List<SketchConstraint> Constraints { get; } = new();

    // ---- Entities --------------------------------------------------------------------

    /// <summary>Adds a point with two new unknowns.</summary>
    /// <param name="u">The initial u coordinate.</param>
    /// <param name="v">The initial v coordinate.</param>
    public SketchPoint AddPoint(double u, double v)
    {
        int i = Points.Count;
        var p = new SketchPoint(System.AddParam(u, $"u{i}"), System.AddParam(v, $"v{i}"));
        Points.Add(p);
        return p;
    }

    /// <summary>Adds a line segment between two existing points.</summary>
    /// <param name="a">The start point.</param>
    /// <param name="b">The end point.</param>
    /// <param name="construction">Whether this is a construction line, left out of the profile.</param>
    public SketchLine AddLine(SketchPoint a, SketchPoint b, bool construction = false)
    {
        var l = new SketchLine(a, b) { Construction = construction };
        Lines.Add(l);
        return l;
    }

    /// <summary>Adds a line segment between two new points.</summary>
    /// <param name="u0">The initial u coordinate of the start point.</param>
    /// <param name="v0">The initial v coordinate of the start point.</param>
    /// <param name="u1">The initial u coordinate of the end point.</param>
    /// <param name="v1">The initial v coordinate of the end point.</param>
    public SketchLine AddLine(double u0, double v0, double u1, double v1) =>
        AddLine(AddPoint(u0, v0), AddPoint(u1, v1));

    /// <summary>Adds a circle with a new unknown radius.</summary>
    /// <param name="center">The center point.</param>
    /// <param name="radius">The initial radius.</param>
    public SketchCircle AddCircle(SketchPoint center, double radius)
    {
        var c = new SketchCircle(center, System.AddParam(radius, $"r{Circles.Count}"));
        Circles.Add(c);
        return c;
    }

    /// <summary>
    /// Adds an arc, counter-clockwise from <paramref name="start"/> to <paramref name="end"/>,
    /// and an equation that keeps both endpoints at the same distance from the center.
    /// </summary>
    /// <param name="center">The center point.</param>
    /// <param name="start">The start point.</param>
    /// <param name="end">The end point.</param>
    public SketchArc AddArc(SketchPoint center, SketchPoint start, SketchPoint end)
    {
        var a = new SketchArc(center, start, end);
        Arcs.Add(a);
        // An arc's endpoints are both on its circle.
        System.AddEquation(Distance(center, start) - Distance(center, end), a);
        return a;
    }

    // ---- Expression helpers ----------------------------------------------------------

    private static Expr Distance(SketchPoint a, SketchPoint b) =>
        ((Expr.From(a.U) - b.U).Square() + (Expr.From(a.V) - b.V).Square()).Sqrt();

    /// <summary>Signed distance from p to the line through a and b
    /// (ConstraintBase::PointLineDistance).</summary>
    private static Expr PointLineDistance(SketchPoint p, SketchLine ln)
    {
        Expr ua = ln.A.U, va = ln.A.V, ub = ln.B.U, vb = ln.B.V;
        Expr du = ua - ub, dv = va - vb;
        Expr m = (du.Square() + dv.Square()).Sqrt();
        Expr proj = dv * (ua - p.U) - du * (va - p.V);
        return proj / m;
    }

    private static (Expr du, Expr dv) Dir(SketchLine l) =>
        (Expr.From(l.B.U) - l.A.U, Expr.From(l.B.V) - l.A.V);

    /// <summary>Cosine of the angle between two direction vectors
    /// (ConstraintBase::DirectionCosine in a workplane).</summary>
    private static Expr DirectionCosine((Expr u, Expr v) a, (Expr u, Expr v) b)
    {
        Expr maga = (a.u.Square() + a.v.Square()).Sqrt();
        Expr magb = (b.u.Square() + b.v.Square()).Sqrt();
        Expr dot = a.u * b.u + a.v * b.v;
        return dot / (maga * magb);
    }

    private SketchConstraint Add(string kind, params Expr[] exprs)
    {
        var eqs = new List<Equation>();
        var c = new SketchConstraint(kind, eqs);
        foreach (Expr e in exprs) eqs.Add(System.AddEquation(e, c));
        Constraints.Add(c);
        return c;
    }

    // ---- Constraints -----------------------------------------------------------------

    /// <summary>The two points coincide.</summary>
    public SketchConstraint Coincident(SketchPoint a, SketchPoint b) =>
        Add("points-coincident", Expr.From(a.U) - b.U, Expr.From(a.V) - b.V);

    /// <summary>The distance between two points is <paramref name="d"/>.</summary>
    public SketchConstraint Distance(SketchPoint a, SketchPoint b, double d) =>
        Add("pt-pt-distance", Distance(a, b) - d);

    /// <summary>The length of the line is <paramref name="d"/>.</summary>
    public SketchConstraint Length(SketchLine l, double d) => Distance(l.A, l.B, d);

    /// <summary>The line is parallel to the u axis.</summary>
    public SketchConstraint Horizontal(SketchLine l) => Add("horizontal", Expr.From(l.A.V) - l.B.V);
    /// <summary>The line is parallel to the v axis.</summary>
    public SketchConstraint Vertical(SketchLine l) => Add("vertical", Expr.From(l.A.U) - l.B.U);

    /// <summary>The point lies on the infinite line through the segment.</summary>
    public SketchConstraint PointOnLine(SketchPoint p, SketchLine l) =>
        Add("pt-on-line", PointLineDistance(p, l));

    /// <summary>The signed distance from the point to the infinite line through the segment is <paramref name="d"/>.</summary>
    public SketchConstraint PointLineDistance(SketchPoint p, SketchLine l, double d) =>
        Add("pt-line-distance", PointLineDistance(p, l) - d);

    /// <summary>The 2D cross product of the directions is zero.</summary>
    /// <param name="a">The first line.</param>
    /// <param name="b">The second line.</param>
    public SketchConstraint Parallel(SketchLine a, SketchLine b)
    {
        var (dua, dva) = Dir(a);
        var (dub, dvb) = Dir(b);
        return Add("parallel", dua * dvb - dva * dub);
    }

    /// <summary>The lines are perpendicular: the cosine of the angle between them is zero.</summary>
    public SketchConstraint Perpendicular(SketchLine a, SketchLine b) =>
        Add("perpendicular", DirectionCosine(Dir(a), Dir(b)));

    /// <summary>Angle between the line directions, in degrees.</summary>
    /// <param name="a">The first line.</param>
    /// <param name="b">The second line.</param>
    /// <param name="degrees">The angle between the directions A→B of the lines, 0 to 180.</param>
    public SketchConstraint Angle(SketchLine a, SketchLine b, double degrees) =>
        Add("angle", DirectionCosine(Dir(a), Dir(b)) - Math.Cos(degrees * Math.PI / 180));

    /// <summary>The two lines have the same length.</summary>
    public SketchConstraint EqualLength(SketchLine a, SketchLine b) =>
        Add("equal-length", Distance(a.A, a.B) - Distance(b.A, b.B));

    /// <summary>The point lies on the circle.</summary>
    public SketchConstraint PointOnCircle(SketchPoint p, SketchCircle c) =>
        Add("pt-on-circle", Distance(p, c.Center) - c.Radius);

    /// <summary>The point lies on the circle of the arc (not necessarily between its endpoints).</summary>
    public SketchConstraint PointOnArc(SketchPoint p, SketchArc a) =>
        Add("pt-on-arc", Distance(p, a.Center) - Distance(a.Start, a.Center));

    /// <summary>The diameter of the circle is <paramref name="d"/>.</summary>
    public SketchConstraint Diameter(SketchCircle c, double d) =>
        Add("diameter", Expr.From(c.Radius) * 2.0 - d);

    /// <summary>The radius of the arc is <paramref name="r"/>.</summary>
    public SketchConstraint ArcRadius(SketchArc a, double r) =>
        Add("arc-radius", Distance(a.Center, a.Start) - r);

    /// <summary>The two circles have the same radius.</summary>
    public SketchConstraint EqualRadius(SketchCircle a, SketchCircle b) =>
        Add("equal-radius", Expr.From(a.Radius) - b.Radius);

    /// <summary>The point is the midpoint of the line.</summary>
    public SketchConstraint AtMidpoint(SketchPoint p, SketchLine l) =>
        Add("at-midpoint",
            Expr.From(p.U) * 2.0 - (Expr.From(l.A.U) + l.B.U),
            Expr.From(p.V) * 2.0 - (Expr.From(l.A.V) + l.B.V));

    /// <summary>a and b are mirror images across the workplane's vertical axis (u = 0).</summary>
    /// <param name="a">The first point.</param>
    /// <param name="b">The second point.</param>
    public SketchConstraint SymmetricHorizontal(SketchPoint a, SketchPoint b) =>
        Add("symmetric-horiz", Expr.From(a.V) - b.V, Expr.From(a.U) + b.U);

    /// <summary>a and b are mirror images across the workplane's horizontal axis (v = 0).</summary>
    /// <param name="a">The first point.</param>
    /// <param name="b">The second point.</param>
    public SketchConstraint SymmetricVertical(SketchPoint a, SketchPoint b) =>
        Add("symmetric-vert", Expr.From(a.U) - b.U, Expr.From(a.V) + b.V);

    /// <summary>a and b are mirror images across line l.</summary>
    /// <param name="a">The first point.</param>
    /// <param name="b">The second point.</param>
    /// <param name="l">The line of symmetry.</param>
    public SketchConstraint SymmetricLine(SketchPoint a, SketchPoint b, SketchLine l)
    {
        // The segment ab is perpendicular to l, and its midpoint is on l.
        var (du, dv) = Dir(l);
        Expr abu = Expr.From(b.U) - a.U, abv = Expr.From(b.V) - a.V;
        Expr perp = abu * du + abv * dv;

        Expr ua = l.A.U, va = l.A.V;
        Expr mu = (Expr.From(a.U) + b.U) / 2.0, mv = (Expr.From(a.V) + b.V) / 2.0;
        Expr m = (du.Square() + dv.Square()).Sqrt();
        Expr onLine = (dv * (ua - mu) - du * (va - mv)) / m;
        return Add("symmetric-line", perp, onLine);
    }

    /// <summary>The line is tangent to the arc where they meet: the radius to the arc
    /// endpoint the line touches is perpendicular to the line. (The endpoints should also
    /// be made coincident.)</summary>
    /// <param name="arc">The arc.</param>
    /// <param name="line">The line.</param>
    /// <param name="atStart">Whether the line touches the start (<see langword="true"/>) or the end of the arc.</param>
    public SketchConstraint Tangent(SketchArc arc, SketchLine line, bool atStart)
    {
        SketchPoint end = atStart ? arc.Start : arc.End;
        (Expr, Expr) radius = (Expr.From(end.U) - arc.Center.U, Expr.From(end.V) - arc.Center.V);
        return Add("arc-line-tangent", DirectionCosine(radius, Dir(line)));
    }

    /// <summary>Fix a point at given coordinates, as an equation (unlike
    /// <see cref="SketchPoint.Fixed"/>, which removes the unknowns).</summary>
    /// <param name="p">The point to fix.</param>
    /// <param name="u">The u coordinate.</param>
    /// <param name="v">The v coordinate.</param>
    public SketchConstraint WhereDragged(SketchPoint p, double u, double v) =>
        Add("where-dragged", Expr.From(p.U) - u, Expr.From(p.V) - v);

    /// <summary>Remove a constraint and its equations.</summary>
    /// <param name="c">The constraint to remove.</param>
    public void Remove(SketchConstraint c)
    {
        Constraints.Remove(c);
        foreach (Equation e in c.Equations) System.Equations.Remove(e);
    }

    // ---- Solving and output ----------------------------------------------------------

    /// <summary>Solve; <see cref="SolveReport.Bad"/> lists <see cref="SketchConstraint"/>s
    /// to look at.</summary>
    /// <param name="findBad">If the system is inconsistent, find which constraints, removed alone, would fix it.</param>
    /// <param name="findFree">Mark parameters that could still move freely (<see cref="Param.Free"/>).</param>
    public SolveReport Solve(bool findBad = true, bool findFree = false) =>
        System.Solve(findBad, findFree);

    /// <summary>The sketch geometry as curves in 3D, in the plane through
    /// <paramref name="origin"/> spanned by the unit vectors u and v. Lines become degree-1
    /// Beziers and circles/arcs exact rational quadratics, ready for
    /// <see cref="SBezierLoopSet.From"/>.</summary>
    /// <param name="origin">The 3D position of the sketch origin.</param>
    /// <param name="u">The 3D direction of the sketch's u axis.</param>
    /// <param name="v">The 3D direction of the sketch's v axis.</param>
    public SBezierList ToBeziers(Vector origin, Vector u, Vector v)
    {
        Vector To3d(Point2d p) => origin.Plus(u.ScaledBy(p.X)).Plus(v.ScaledBy(p.Y));
        Vector n = u.Cross(v);
        var list = new SBezierList();

        foreach (SketchLine l in Lines.Where(l => !l.Construction)) list.L.Add(SBezier.From(To3d(l.A.Value), To3d(l.B.Value)));

        foreach (SketchCircle c in Circles)
        {
            Vector center = To3d(c.Center.Value);
            Vector start = center.Plus(u.ScaledBy(c.Radius.Value));
            list.L.AddRange(SBezier.CircleArcs(center, n, start, 2 * Math.PI));
        }

        foreach (SketchArc a in Arcs)
        {
            Point2d c = a.Center.Value, s = a.Start.Value, f = a.End.Value;
            double thetas = Math.Atan2(s.Y - c.Y, s.X - c.X), thetaf = Math.Atan2(f.Y - c.Y, f.X - c.X);
            double dtheta = MathUtil.WrapNot0(thetaf - thetas, 2 * Math.PI);
            List<SBezier> arcs = SBezier.CircleArcs(To3d(c), n, To3d(s), dtheta);
            // Make the last arc end exactly at the end point.
            arcs[^1].Ctrl[2] = To3d(f);
            list.L.AddRange(arcs);
        }
        return list;
    }

    /// <summary>The sketch geometry as curves in the XY plane.</summary>
    public SBezierList ToBeziers() => ToBeziers(Vector.Zero, Vector.UnitX, Vector.UnitY);
}
