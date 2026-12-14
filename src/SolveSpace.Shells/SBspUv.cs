using SolveSpace.Geometry;
using SolveSpace.Sketch;
using SolveSpace.Surfaces;

namespace SolveSpace.Shells;

/// <summary>How a point or edge in a surface's (u, v) space lies relative to its trim.</summary>
public enum BspClass : uint
{
    /// <summary>Inside the trim region.</summary>
    Inside = 100,
    /// <summary>Outside the trim region.</summary>
    Outside = 200,
    /// <summary>On a trim edge, running the same way.</summary>
    EdgeParallel = 300,
    /// <summary>On a trim edge, running the opposite way.</summary>
    EdgeAntiparallel = 400,
    /// <summary>On a trim edge, crossing it.</summary>
    EdgeOther = 500,
}

/// <summary>
/// A two-dimensional BSP tree of the trim polygon of a surface, in its (u, v) space, to
/// classify points and edges as inside, outside or on the trim (boolean.cpp). Tolerances are
/// applied in xyz: about each point the surface is linearized, so a point is on an edge if
/// its xyz distance to it is less than <see cref="Eps.Length"/>. Trim polygons run clockwise
/// in uv: the region inside is to the right of the edges.
/// </summary>
public sealed class SBspUv
{
    /// <summary>The endpoints of the edge stored in this node; it splits the plane along its line.</summary>
    public Point2d A, B;
    /// <summary>The subtrees on the right (inside, positive) and left (outside, negative) of the edge.</summary>
    public SBspUv? Pos, Neg;
    /// <summary>Further edges along the same line.</summary>
    public SBspUv? More;

    /// <summary>Build the tree from edges (in uv, as (u, v, 0)) of the trim polygon. Returns
    /// null for no edges.</summary>
    /// <param name="el">The edges of the trim polygon, as (u, v, 0).</param>
    /// <param name="srf">The surface, used to measure distances in xyz.</param>
    public static SBspUv? From(SEdgeList el, SSurface srf)
    {
        // Insert the longest edges first, for numerical stability of the normals.
        IEnumerable<SEdge> work = el.L.OrderByDescending(e => e.A.Minus(e.B).Magnitude());
        SBspUv? bsp = null;
        foreach (SEdge se in work)
        {
            bsp = InsertOrCreateEdge(bsp, se.A.ProjectXy(), se.B.ProjectXy(), srf);
        }
        return bsp;
    }

    private static void ScalePoints(ref Point2d pt, ref Point2d a, ref Point2d b, SSurface srf)
    {
        srf.TangentsAt(pt.X, pt.Y, out Vector tu, out Vector tv);
        double mu = tu.Magnitude(), mv = tv.Magnitude();
        pt = new Point2d(pt.X * mu, pt.Y * mv);
        a = new Point2d(a.X * mu, a.Y * mv);
        b = new Point2d(b.X * mu, b.Y * mv);
    }

    private static double ScaledSignedDistanceToLine(Point2d pt, Point2d a, Point2d b, SSurface srf)
    {
        ScalePoints(ref pt, ref a, ref b, srf);
        Point2d n = b.Minus(a).Normal().WithMagnitude(1);
        double d = a.Dot(n);
        return pt.Dot(n) - d;
    }

    private static double ScaledDistanceToLine(Point2d pt, Point2d a, Point2d b, bool asSegment, SSurface srf)
    {
        ScalePoints(ref pt, ref a, ref b, srf);
        return pt.DistanceToLine(a, b, asSegment);
    }

    private static SBspUv InsertOrCreateEdge(SBspUv? where, Point2d ea, Point2d eb, SSurface srf)
    {
        if (where == null) return new SBspUv { A = ea, B = eb };
        where.InsertEdge(ea, eb, srf);
        return where;
    }

    /// <summary>Inserts an edge into the tree, splitting it where it crosses the line of a node.</summary>
    /// <param name="ea">The start of the edge, in (u, v).</param>
    /// <param name="eb">The end of the edge, in (u, v).</param>
    /// <param name="srf">The surface, used to measure distances in xyz.</param>
    public void InsertEdge(Point2d ea, Point2d eb, SSurface srf)
    {
        double dea = ScaledSignedDistanceToLine(ea, A, B, srf),
               deb = ScaledSignedDistanceToLine(eb, A, B, srf);

        if (Math.Abs(dea) < Eps.Length && Math.Abs(deb) < Eps.Length)
        {
            // Line segment is coincident with this one, store in same node
            More = new SBspUv { A = ea, B = eb, More = More };
        }
        else if (Math.Abs(dea) < Eps.Length)
        {
            // Point A lies on this line, but point B does not
            if (deb > 0) Pos = InsertOrCreateEdge(Pos, ea, eb, srf);
            else Neg = InsertOrCreateEdge(Neg, ea, eb, srf);
        }
        else if (Math.Abs(deb) < Eps.Length)
        {
            // Point B lies on this line, but point A does not
            if (dea > 0) Pos = InsertOrCreateEdge(Pos, ea, eb, srf);
            else Neg = InsertOrCreateEdge(Neg, ea, eb, srf);
        }
        else if (dea > 0 && deb > 0)
        {
            Pos = InsertOrCreateEdge(Pos, ea, eb, srf);
        }
        else if (dea < 0 && deb < 0)
        {
            Neg = InsertOrCreateEdge(Neg, ea, eb, srf);
        }
        else
        {
            // New edge crosses this one; we need to split.
            Point2d n = B.Minus(A).Normal().WithMagnitude(1);
            double d = A.Dot(n);
            double t = (d - n.Dot(ea)) / n.Dot(eb.Minus(ea));
            Point2d pi = ea.Plus(eb.Minus(ea).ScaledBy(t));
            if (dea > 0)
            {
                Pos = InsertOrCreateEdge(Pos, ea, pi, srf);
                Neg = InsertOrCreateEdge(Neg, pi, eb, srf);
            }
            else
            {
                Neg = InsertOrCreateEdge(Neg, ea, pi, srf);
                Pos = InsertOrCreateEdge(Pos, pi, eb, srf);
            }
        }
    }

    /// <summary>Classify the point p; if it lies on an edge, then eb (the other end of an
    /// edge from p) says whether that edge runs along the trim edge, and which way.</summary>
    /// <param name="p">The point, in (u, v).</param>
    /// <param name="eb">The other end of an edge from <paramref name="p"/>, in (u, v).</param>
    /// <param name="srf">The surface, used to measure distances in xyz.</param>
    public BspClass ClassifyPoint(Point2d p, Point2d eb, SSurface srf)
    {
        double dp = ScaledSignedDistanceToLine(p, A, B, srf);

        if (Math.Abs(dp) < Eps.Length)
        {
            for (SBspUv? f = this; f != null; f = f.More)
            {
                Point2d ba = f.B.Minus(f.A);
                if (ScaledDistanceToLine(p, f.A, ba, asSegment: true, srf) < Eps.Length)
                {
                    if (ScaledDistanceToLine(eb, f.A, ba, asSegment: false, srf) < Eps.Length)
                    {
                        return ba.Dot(eb.Minus(p)) > 0 ? BspClass.EdgeParallel : BspClass.EdgeAntiparallel;
                    }
                    return BspClass.EdgeOther;
                }
            }
            // Pick arbitrarily which side to send it down, doesn't matter
            return Neg != null ? Neg.ClassifyPoint(p, eb, srf) : BspClass.Outside;
        }
        if (dp > 0) return Pos != null ? Pos.ClassifyPoint(p, eb, srf) : BspClass.Inside;
        return Neg != null ? Neg.ClassifyPoint(p, eb, srf) : BspClass.Outside;
    }

    /// <summary>Classify the edge from ea to eb, by its midpoint.</summary>
    /// <param name="ea">The start of the edge, in (u, v).</param>
    /// <param name="eb">The end of the edge, in (u, v).</param>
    /// <param name="srf">The surface, used to measure distances in xyz.</param>
    public BspClass ClassifyEdge(Point2d ea, Point2d eb, SSurface srf)
    {
        BspClass ret = ClassifyPoint(ea.Plus(eb).ScaledBy(0.5), eb, srf);
        if (ret == BspClass.EdgeOther)
        {
            // Perhaps the edge is tangent at its midpoint (and we failed to split it
            // earlier); try a different point on the edge.
            ret = ClassifyPoint(ea.Plus(eb.Minus(ea).ScaledBy(0.294)), eb, srf);
        }
        return ret;
    }

    /// <summary>The smallest distance, approximately in xyz, from <paramref name="p"/> to an edge of the tree.</summary>
    /// <param name="p">The point, in (u, v).</param>
    /// <param name="srf">The surface, used to measure distances in xyz.</param>
    public double MinimumDistanceToEdge(Point2d p, SSurface srf)
    {
        double dn = Neg?.MinimumDistanceToEdge(p, srf) ?? Eps.VeryPositive;
        double dp = Pos?.MinimumDistanceToEdge(p, srf) ?? Eps.VeryPositive;

        Point2d a = A, b = B;
        ScalePoints(ref p, ref a, ref b, srf);
        double d = p.DistanceToLine(a, b.Minus(a), asSegment: true);
        return Math.Min(d, Math.Min(dn, dp));
    }
}
