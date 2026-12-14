using SolveSpace.Geometry;

namespace SolveSpace.Sketch;

/// <summary>
/// A closed polyline. By convention the last point repeats the first (src/polygon.cpp).
/// </summary>
public sealed class SContour
{
    /// <summary>A general-purpose marker; <see cref="SPolygon.FixContourDirections"/> sets it to 1 for reversed contours.</summary>
    public int Tag;
    /// <summary>How many other contours of the polygon enclose this one; set by <see cref="SPolygon.FixContourDirections"/>.</summary>
    public int TimesEnclosed;
    /// <summary>The point with the smallest x coordinate; set by <see cref="FindPointWithMinX"/>.</summary>
    public Vector XminPt;
    /// <summary>The vertices; the last one repeats the first.</summary>
    public List<SPoint> L = new();

    /// <summary>The number of vertices, including the repeated last one.</summary>
    public int Count => L.Count;

    /// <summary>Appends a vertex.</summary>
    public void AddPoint(Vector p) => L.Add(new SPoint(p));

    /// <summary>Sets the tag of every vertex to 0.</summary>
    public void ClearTags()
    {
        foreach (SPoint p in L) p.Tag = 0;
    }

    /// <summary>The positions of the vertices.</summary>
    public IEnumerable<Vector> Points => L.Select(p => p.P);

    /// <summary>Appends an edge for each pair of consecutive vertices to <paramref name="el"/>.</summary>
    public void MakeEdgesInto(SEdgeList el)
    {
        for (int i = 0; i < L.Count - 1; i++) el.AddEdge(L[i].P, L[i + 1].P);
    }

    /// <summary>Appends copies of the vertices to <paramref name="dest"/>.</summary>
    public void CopyInto(SContour dest)
    {
        foreach (SPoint sp in L) dest.AddPoint(sp.P);
    }

    /// <summary>A deep copy of the contour.</summary>
    public SContour Clone()
    {
        var c = new SContour { Tag = Tag, TimesEnclosed = TimesEnclosed, XminPt = XminPt };
        c.L = L.Select(p => p.Clone()).ToList();
        return c;
    }

    /// <summary>Sets <see cref="XminPt"/> to the vertex with the smallest x coordinate.</summary>
    public void FindPointWithMinX()
    {
        XminPt = new Vector(Eps.VeryPositive, Eps.VeryPositive, Eps.VeryPositive);
        foreach (SPoint sp in L)
        {
            if (sp.P.X < XminPt.X) XminPt = sp.P;
        }
    }

    /// <summary>The unit normal, from the largest cross product of consecutive edges.</summary>
    public Vector ComputeNormal()
    {
        Vector n = Vector.Zero;
        for (int i = 0; i < L.Count - 2; i++)
        {
            Vector u = L[i + 1].P.Minus(L[i].P).WithMagnitude(1);
            Vector v = L[i + 2].P.Minus(L[i + 1].P).WithMagnitude(1);
            Vector nt = u.Cross(v);
            if (nt.Magnitude() > n.Magnitude()) n = nt;
        }
        return n.WithMagnitude(1);
    }

    /// <summary>The midpoint of the first edge, which is safer than a vertex for point-in-polygon tests.</summary>
    /// <exception cref="InvalidOperationException">The contour has fewer than two points.</exception>
    public Vector AnyEdgeMidpoint()
    {
        if (L.Count < 2) throw new InvalidOperationException("Need two points to find a midpoint");
        return L[0].P.Plus(L[1].P).ScaledBy(0.5);
    }

    /// <summary>
    /// SolveSpace's "clockwise" test: <see langword="true"/> if
    /// <see cref="SignedAreaProjdToNormal"/> is negative, or if <paramref name="n"/> is
    /// (near-)zero.
    /// </summary>
    /// <remarks>
    /// The name is kept from SolveSpace. Geometrically, in the right-handed basis (u, v, n), a
    /// negative area means the contour runs counter-clockwise.
    /// </remarks>
    /// <param name="n">The normal of the projection plane.</param>
    public bool IsClockwiseProjdToNormal(Vector n)
    {
        // Degenerate things might happen as we draw; doesn't really matter what we do then.
        if (n.Magnitude() < 0.01) return true;
        return SignedAreaProjdToNormal(n) < 0;
    }

    /// <summary>Signed area of the contour projected into a plane with normal n, by the
    /// trapezoid formula sum(v*du). Note SolveSpace's convention: this is positive when the
    /// contour runs clockwise about n (in the right-handed basis u, v, n), which is the
    /// direction <see cref="SPolygon.FixContourDirections"/> gives outer contours.</summary>
    /// <param name="n">The normal of the projection plane.</param>
    public double SignedAreaProjdToNormal(Vector n)
    {
        // An arbitrary 2d coordinate system that has n as its normal
        Vector u = n.Normal(0), v = n.Normal(1);

        double area = 0;
        for (int i = 0; i < L.Count - 1; i++)
        {
            double u0 = L[i].P.Dot(u), v0 = L[i].P.Dot(v);
            double u1 = L[i + 1].P.Dot(u), v1 = L[i + 1].P.Dot(v);
            area += ((v0 + v1) / 2) * (u1 - u0);
        }
        return area;
    }

    /// <summary>Point-in-polygon by ray crossing, projected along n. The contour must be
    /// exactly closed.</summary>
    /// <param name="n">The projection direction.</param>
    /// <param name="p">The point to test.</param>
    public bool ContainsPointProjdToNormal(Vector n, Vector p)
    {
        Vector u = n.Normal(0), v = n.Normal(1);
        double up = p.Dot(u), vp = p.Dot(v);

        bool inside = false;
        int cnt = L.Count - 1;
        for (int i = 0; i < cnt; i++)
        {
            double ua = L[i].P.Dot(u), va = L[i].P.Dot(v);
            double ub = L[(i + 1) % cnt].P.Dot(u), vb = L[(i + 1) % cnt].P.Dot(v);

            if ((((va <= vp) && (vp < vb)) || ((vb <= vp) && (vp < va))) &&
                (up < (ub - ua) * (vp - va) / (vb - va) + ua))
            {
                inside = !inside;
            }
        }
        return inside;
    }

    /// <summary>Reverses the direction of the contour in place.</summary>
    public void Reverse() => L.Reverse();

    /// <summary>
    /// Low-quality cutter radius compensation: offset by r, rounding outside corners with
    /// 6 degree steps and mitering inside corners. Assumes the contour lies in the xy plane.
    /// </summary>
    /// <param name="dest">The contour to append the offset points to.</param>
    /// <param name="r">The offset distance; the sign selects the side.</param>
    public void OffsetInto(SContour dest, double r)
    {
        int n = L.Count;
        for (int i = 0; i < n; i++)
        {
            Vector a = L[MathUtil.Wrap(i - 1, n - 1)].P,
                   b = L[MathUtil.Wrap(i, n - 1)].P,
                   c = L[MathUtil.Wrap(i + 1, n - 1)].P;

            Vector dp = a.Minus(b);
            double thetap = Math.Atan2(dp.Y, dp.X);
            Vector dn = b.Minus(c);
            double thetan = Math.Atan2(dn.Y, dn.X);

            // A short line segment in a badly-generated polygon might look okay but screw up
            // our sense of direction.
            if (dp.Magnitude() < Eps.Length || dn.Magnitude() < Eps.Length) continue;

            if (thetan > thetap && (thetan - thetap) > Math.PI) thetap += 2 * Math.PI;
            if (thetan < thetap && (thetap - thetan) > Math.PI) thetan += 2 * Math.PI;

            if (Math.Abs(thetan - thetap) < Math.PI / 180)
            {
                dest.AddPoint(new(b.X - r * Math.Sin(thetap), b.Y + r * Math.Cos(thetap), 0));
            }
            else if (thetan < thetap)
            {
                // An inside corner: intersect the two offset edges.
                double px0 = b.X - r * Math.Sin(thetap), py0 = b.Y + r * Math.Cos(thetap);
                double pdx = Math.Cos(thetap), pdy = Math.Sin(thetap);
                double nx0 = b.X - r * Math.Sin(thetan), ny0 = b.Y + r * Math.Cos(thetan);
                double ndx = Math.Cos(thetan), ndy = Math.Sin(thetan);

                IntersectionOfLines(px0, py0, pdx, pdy, nx0, ny0, ndx, ndy, out double x, out double y);
                dest.AddPoint(new(x, y, 0));
            }
            else if (Math.Abs(thetap - thetan) < (6 * Math.PI) / 180)
            {
                dest.AddPoint(new(b.X - r * Math.Sin(thetap), b.Y + r * Math.Cos(thetap), 0));
                dest.AddPoint(new(b.X - r * Math.Sin(thetan), b.Y + r * Math.Cos(thetan), 0));
            }
            else
            {
                for (double theta = thetap; theta <= thetan; theta += (6 * Math.PI) / 180)
                {
                    dest.AddPoint(new(b.X - r * Math.Sin(theta), b.Y + r * Math.Cos(theta), 0));
                }
            }
        }
    }

    /// <summary>Intersection of two 2D lines given in point-direction form. False if they
    /// are parallel.</summary>
    internal static bool IntersectionOfLines(double x0A, double y0A, double dxA, double dyA,
                                             double x0B, double y0B, double dxB, double dyB,
                                             out double xi, out double yi)
    {
        xi = yi = 0;
        double a00, a01, a10, a11, b0, b1;
        // x*dy - y*dx = (x0*dy - y0*dx), written pre-pivoted.
        if (Math.Abs(dyA) > Math.Abs(dyB))
        {
            a00 = dyA; a01 = -dxA; b0 = x0A * dyA - y0A * dxA;
            a10 = dyB; a11 = -dxB; b1 = x0B * dyB - y0B * dxB;
        }
        else
        {
            a10 = dyA; a11 = -dxA; b1 = x0A * dyA - y0A * dxA;
            a00 = dyB; a01 = -dxB; b0 = x0B * dyB - y0B * dxB;
        }

        if (Math.Abs(a00 * a11 - a01 * a10) < Eps.Length) return false;

        double v = a10 / a00;
        a11 -= a01 * v;
        b1 -= b0 * v;

        yi = b1 / a11;
        xi = (b0 - a01 * yi) / a00;
        return true;
    }

    /// <summary>Formats the number of points.</summary>
    public override string ToString() => $"SContour({L.Count} points)";
}
