using SolveSpace.Geometry;
using SolveSpace.Sketch;

namespace SolveSpace.Surfaces;

/// <summary>
/// Triangulation of polygons in the uv plane of a surface (src/srf/triangulate.cpp): holes
/// are merged into their outer contour by bridges, then the contour is triangulated by ear
/// clipping. For curved surfaces a grid of quads is laid down first. The mesh is
/// watertight but has no special properties (e.g. it is not Delaunay).
/// </summary>
public static class Triangulation
{
    private static readonly Vector EarNormal = new(0, 0, -1);

    /// <summary>
    /// Triangulate a uv-space polygon of <paramref name="srf"/>, adding the uv triangles to
    /// <paramref name="m"/> (map them through srf.PointAt for xyz). The polygon is consumed.
    /// Returns false if some hole could not be bridged or no ear could be found.
    /// </summary>
    /// <param name="poly">The polygon in (u, v) coordinates; its contours are consumed.</param>
    /// <param name="m">The mesh that receives the triangles, in (u, v) coordinates.</param>
    /// <param name="srf">The surface, used to scale tolerances and choose ears that follow it.</param>
    public static bool UvTriangulateInto(this SPolygon poly, SMesh m, SSurface srf)
    {
        if (poly.L.Count <= 0) return true;
        poly.Normal = Vector.UnitZ;

        while (poly.L.Count > 0)
        {
            poly.FixContourDirections();
            poly.ClearTags();

            // Find a top-level contour, and build bridges to merge all its islands into it.
            SContour? top = poly.L.FirstOrDefault(c => c.TimesEnclosed == 0);
            if (top == null) return false; // polygon has no top-level contours

            // Start with the outer contour
            var merged = new SContour();
            top.Tag = 1;
            top.CopyInto(merged);
            merged.L.RemoveAt(merged.L.Count - 1);

            // List all of the edges, for testing whether bridges work.
            var el = new SEdgeList();
            top.MakeEdgesInto(el);
            var vl = new List<Vector>();

            // Now find all of its holes (and outer contours inside those, which we can merge
            // too).
            foreach (SContour sc in poly.L)
            {
                if (sc.TimesEnclosed != 1 || sc.L.Count < 2) continue;

                // Test the midpoint of an edge; two contours may share a vertex.
                Vector tp = sc.AnyEdgeMidpoint();
                if (top.ContainsPointProjdToNormal(poly.Normal, tp))
                {
                    sc.Tag = 2;
                    sc.MakeEdgesInto(el);
                    sc.FindPointWithMinX();
                }
            }

            for (;;)
            {
                double xmin = 1e10;
                SContour? scmin = null;
                foreach (SContour sc in poly.L)
                {
                    if (sc.Tag != 2) continue;
                    if (sc.XminPt.X < xmin)
                    {
                        xmin = sc.XminPt.X;
                        scmin = sc;
                    }
                }
                if (scmin == null) break;

                if (!merged.BridgeToContour(scmin, el, vl)) return false; // couldn't merge our hole
                scmin.Tag = 3;
            }

            if (!merged.UvTriangulateContourInto(m, srf)) return false;
            poly.L.RemoveAll(c => c.Tag != 0);
        }
        return true;
    }

    /// <summary>Merge the hole <paramref name="sc"/> into this contour by a bridge that
    /// crosses no edge, or directly where they share a vertex.</summary>
    /// <param name="self">The contour to merge into; it should not repeat its first point at the end.</param>
    /// <param name="sc">The hole; <see cref="SContour.FindPointWithMinX"/> must have been called on it.</param>
    /// <param name="avoidEdges">Edges the bridge must not cross; the new bridge is added.</param>
    /// <param name="avoidPts">Points that already start a bridge; the new endpoints are added.</param>
    /// <returns><see langword="true"/> if the hole was merged.</returns>
    public static bool BridgeToContour(this SContour self, SContour sc, SEdgeList avoidEdges, List<Vector> avoidPts)
    {
        List<SPoint> l = self.L;
        bool withbridge = true;

        // Start looking for a bridge on our new hole near its leftmost (min x) point.
        int sco = 0;
        for (int i = 0; i < sc.L.Count - 1; i++)
        {
            if (sc.L[i].P.EqualsExactly(sc.XminPt)) sco = i;
        }

        // And on our merged contour at whichever point is nearest to it.
        int thiso = 0;
        double dmin = 1e10;
        for (int i = 0; i < l.Count - 1; i++)
        {
            double d = l[i].P.Minus(sc.XminPt).MagSquared();
            if (d < dmin)
            {
                dmin = d;
                thiso = i;
            }
        }

        int thisp = 0, scp = 0;
        Vector a = Vector.Zero, b = Vector.Zero;
        bool Avoided(Vector p) => avoidPts.Any(f => f.Equals(p));
        bool found = false;

        // First check if the contours share a point; then merge them there, without a bridge.
        for (int i = 0; i < l.Count && !found; i++)
        {
            thisp = MathUtil.Wrap(i + thiso, l.Count - 1);
            a = l[thisp].P;
            if (Avoided(a)) continue;

            for (int j = 0; j < sc.L.Count - 1; j++)
            {
                scp = MathUtil.Wrap(j + sco, sc.L.Count - 1);
                b = sc.L[scp].P;
                if (a.Equals(b))
                {
                    withbridge = false;
                    found = true;
                    break;
                }
            }
        }

        // If that fails, look for a bridge that does not intersect any edges.
        for (int i = 0; i < l.Count && !found; i++)
        {
            thisp = MathUtil.Wrap(i + thiso, l.Count);
            a = l[thisp].P;
            if (Avoided(a)) continue;

            for (int j = 0; j < sc.L.Count - 1; j++)
            {
                scp = MathUtil.Wrap(j + sco, sc.L.Count - 1);
                b = sc.L[scp].P;
                if (Avoided(b)) continue;

                if (avoidEdges.AnyEdgeCrossings(a, b) == 0)
                {
                    found = true;
                    break;
                }
            }
        }

        // Tried all the possibilities, didn't find an edge
        if (!found) return false;

        var merged = new List<SPoint>();
        for (int i = 0; i < l.Count; i++)
        {
            if (withbridge || i != thisp) merged.Add(new SPoint(l[i].P));
            if (i == thisp)
            {
                // less than or equal; need to duplicate the join point
                for (int j = 0; j <= sc.L.Count - 1; j++)
                {
                    int jp = MathUtil.Wrap(j + scp, sc.L.Count - 1);
                    merged.Add(new SPoint(sc.L[jp].P));
                }
                // and likewise duplicate join point for the outer curve
                if (withbridge) merged.Add(new SPoint(l[i].P));
            }
        }

        // Future bridges mustn't cross our bridge, and it's tricky to get things right if
        // two bridges come from the same point.
        if (withbridge)
        {
            avoidEdges.AddEdge(a, b);
            avoidPts.Add(a);
        }
        avoidPts.Add(b);

        self.L = merged;
        return true;
    }

    private static bool IsEmptyTriangle(this SContour c, int ap, int bp, int cp)
    {
        var tr = new STriangle(c.L[ap].P, c.L[bp].P, c.L[cp].P);
        Vector maxv = tr.A, minv = tr.A;
        (maxv, minv) = Vector.MakeMaxMin(tr.B, maxv, minv);
        (maxv, minv) = Vector.MakeMaxMin(tr.C, maxv, minv);

        for (int i = 0; i < c.L.Count; i++)
        {
            if (i == ap || i == bp || i == cp) continue;
            Vector p = c.L[i].P;
            if (p.OutsideAndNotOn(maxv, minv)) continue;
            // A point on the edge of the triangle is inside, and so makes it a non-ear; but
            // a point on a vertex is "outside", which is necessary to make bridges work.
            if (p.EqualsExactly(tr.A) || p.EqualsExactly(tr.B) || p.EqualsExactly(tr.C)) continue;
            if (tr.ContainsPointProjd(EarNormal, p)) return false;
        }
        return true;
    }

    // Test if ray b->d passes through triangle a,b,c
    private static bool RayIsInside(Vector a, Vector c, Vector b, Vector d)
    {
        // coincident edges are not considered to intersect the triangle
        if (d.Equals(a) || d.Equals(c)) return false;
        Vector ba = a.Minus(b), bc = c.Minus(b), bd = d.Minus(b);

        // Only the sign of each product counts, since a thin triangle can have tiny products
        // with the ray well inside it.
        if ((bd.X * ba.Y + bd.Y * -ba.X) * (bc.X * ba.Y + bc.Y * -ba.X) <= 0.0) return false;
        if ((bd.X * bc.Y + bd.Y * -bc.X) * (ba.X * bc.Y + ba.Y * -bc.X) <= 0.0) return false;
        return true;
    }

    /// <summary>
    /// Tests whether the vertex <paramref name="bp"/> of a contour in the uv plane is an ear:
    /// convex, and with no other vertex inside the triangle it forms with its neighbors.
    /// </summary>
    /// <param name="c">The contour, without a repeated last point.</param>
    /// <param name="bp">The index of the vertex.</param>
    /// <param name="scaledEps">The length tolerance scaled into uv space.</param>
    public static bool IsEar(this SContour c, int bp, double scaledEps)
    {
        int n = c.L.Count;
        int ap = MathUtil.Wrap(bp - 1, n), cp = MathUtil.Wrap(bp + 1, n);
        var tr = new STriangle(c.L[ap].P, c.L[bp].P, c.L[cp].P);

        if (tr.A.Equals(tr.C))
        {
            // Two coincident and anti-parallel edges: zero area, but we can clip it.
            return true;
        }

        if (tr.Normal().Dot(EarNormal) < scaledEps)
        {
            // This vertex is reflex, or between two collinear edges; not an ear.
            return false;
        }

        Vector maxv = tr.A, minv = tr.A;
        (maxv, minv) = Vector.MakeMaxMin(tr.B, maxv, minv);
        (maxv, minv) = Vector.MakeMaxMin(tr.C, maxv, minv);

        for (int i = 0; i < n; i++)
        {
            if (i == ap || i == bp || i == cp) continue;
            Vector p = c.L[i].P;
            if (p.OutsideAndNotOn(maxv, minv)) continue;

            if (p.EqualsExactly(tr.A) || p.EqualsExactly(tr.C)) continue;
            // Points coincident with bp are allowed for bridges, but edges from that other
            // point must not cross through our triangle.
            if (p.EqualsExactly(tr.B))
            {
                Vector jp = c.L[MathUtil.Wrap(i - 1, n)].P, kp = c.L[MathUtil.Wrap(i + 1, n)].P;
                // two consecutive bridges (A,B,C) and later (C,B,A) are not an ear
                if (jp.Equals(tr.C) && kp.Equals(tr.A)) return false;
                if (!RayIsInside(tr.A, tr.C, p, jp) && !RayIsInside(tr.A, tr.C, p, kp)) continue;
            }

            if (tr.ContainsPointProjd(EarNormal, p)) return false;
        }
        return true;
    }

    private static void ClipEarInto(this SContour c, SMesh m, int bp, double scaledEps)
    {
        int n = c.L.Count;
        int ap = MathUtil.Wrap(bp - 1, n), cp = MathUtil.Wrap(bp + 1, n);
        var tr = new STriangle(c.L[ap].P, c.L[bp].P, c.L[cp].P);
        // A vertex with more than two edges makes zero-area triangles, which are culled.
        if (tr.Normal().MagSquared() >= scaledEps * scaledEps) m.AddTriangle(tr);

        // By deleting the point at bp, we may change the ear-ness of its neighbours.
        c.L[ap].Ear = EarType.Unknown;
        c.L[cp].Ear = EarType.Unknown;

        c.ClearTags();
        c.L[bp].Tag = 1;
        // Where pieces of a face touch at a point, clipping away the last of one piece leaves
        // the point twice in a row; keep just one.
        if (n > 4 && c.L[ap].P.Equals(c.L[cp].P))
        {
            c.L[MathUtil.Wrap(cp + 1, n)].Ear = EarType.Unknown;
            c.L[cp].Tag = 1;
        }
        c.L.RemoveAll(p => p.Tag != 0);
    }

    /// <summary>Ear-clip a single (bridged) contour in the uv plane.</summary>
    /// <param name="c">The contour, without a repeated last point; it is consumed.</param>
    /// <param name="m">The mesh that receives the triangles, in (u, v) coordinates.</param>
    /// <param name="srf">The surface, used to scale tolerances and choose ears that follow it.</param>
    /// <returns><see langword="true"/> unless no ear could be found.</returns>
    public static bool UvTriangulateContourInto(this SContour c, SMesh m, SSurface srf)
    {
        srf.TangentsAt(0.5, 0.5, out Vector tu, out Vector tv);
        double s = Math.Sqrt(tu.MagSquared() + tv.MagSquared());
        // Scale the epsilon semi-reasonably from xyz to uv.
        double scaledEps = Eps.Length / s;
        List<SPoint> l = c.L;

        // Clean the original contour by removing any zero-length edges.
        c.ClearTags();
        if (l.Count == 0) return true;
        l[0].Ear = EarType.Unknown;
        for (int i = 1; i < l.Count; i++)
        {
            l[i].Ear = EarType.Unknown;
            if (l[i].P.Equals(l[i - 1].P)) l[i].Tag = 1;
        }
        if (l[0].P.Equals(l[^1].P)) l[^1].Tag = 1;
        l.RemoveAll(p => p.Tag != 0);

        // Handle simple triangle fans all at once. This pass is optional.
        if (srf.DegM == 1 && srf.DegN == 1) TriangulateFans(c, m, scaledEps);
        l = c.L;

        bool toggle = false;
        double chordTol = Tolerances.ChordTolMm;
        while (l.Count > 3)
        {
            int bestEar = -1;
            double bestChordTol = Eps.VeryPositive;
            // Alternate the starting position so we generate strip-like triangulations
            // instead of fan-like
            toggle = !toggle;
            int offset = toggle ? -1 : 0;
            for (int i = 0; i < l.Count; i++)
            {
                int ear = MathUtil.Wrap(i + offset, l.Count);
                if (l[ear].Ear == EarType.Unknown)
                {
                    l[ear].Ear = c.IsEar(ear, scaledEps) ? EarType.Ear : EarType.NotEar;
                }
                if (l[ear].Ear == EarType.Ear)
                {
                    if (srf.DegM == 1 && srf.DegN == 1)
                    {
                        // This is a plane; any ear is a good ear.
                        bestEar = ear;
                        break;
                    }
                    // On a curved surface, prefer ears that stay close to the surface.
                    Vector prev = l[MathUtil.Wrap(i + offset - 1, l.Count)].P,
                           next = l[MathUtil.Wrap(i + offset + 1, l.Count)].P;
                    double tol = srf.ChordToleranceForEdge(prev, next);
                    if (tol < bestChordTol - scaledEps)
                    {
                        bestEar = ear;
                        bestChordTol = tol;
                    }
                    if (bestChordTol < 0.1 * chordTol) break;
                }
            }
            if (bestEar < 0) return false; // couldn't find an ear
            c.ClipEarInto(m, bestEar, scaledEps);
            l = c.L;
        }

        if (l.Count == 3) c.ClipEarInto(m, 0, scaledEps); // add the last triangle
        return true;
    }

    private static void TriangulateFans(SContour c, SMesh m, double scaledEps)
    {
        List<SPoint> l = c.L;
        c.ClearTags();
        int j = 0, pstart = 0;
        double elen = -1.0, oldspan = 0.0;
        for (int i = 1; i < l.Count; i++)
        {
            Vector ab = l[i].P.Minus(l[i - 1].P);
            // first time just measure the segment
            if (elen < 0.0)
            {
                elen = ab.Dot(ab);
                oldspan = elen;
                j = 1;
                continue;
            }
            // Consecutive segments of similar size which are also ears, where the group
            // forms a convex ear.
            bool end = false;
            double ratio = ab.Dot(ab) / elen;
            if (ratio < 0.25 || ratio > 4.0) end = true;

            double slen = l[pstart].P.Minus(l[i].P).MagSquared();
            if (slen < oldspan) end = true;

            if (!c.IsEar(i - 1, scaledEps)) end = true;
            if (j > 0 && !c.IsEmptyTriangle(pstart, i - 1, i)) end = true;
            if (!end)
            {
                j++;
                oldspan = slen;
            }
            if (i == l.Count - 1) end = true;
            if (end)
            {
                // triangulate the fan and tag the vertices
                if (j > 3)
                {
                    Vector center = l[pstart + 1].P.Plus(l[pstart + j - 1].P).ScaledBy(0.5);
                    for (int x = 0; x < j; x++) m.AddTriangle(new STriangle(center, l[pstart + x].P, l[pstart + x + 1].P));
                    for (int x = 1; x < j; x++) l[pstart + x].Tag = 1;
                    m.AddTriangle(new STriangle(center, l[pstart + j].P, l[pstart].P));
                }
                pstart = i - 1;
                elen = ab.Dot(ab);
                oldspan = elen;
                j = 1;
            }
        }
        l.RemoveAll(p => p.Tag != 0);
    }

    /// <summary>
    /// Triangulate a uv polygon on a curved surface: lay down an adaptive grid of quads, keep
    /// those fully inside the polygon as two triangles each, and ear-clip what remains.
    /// </summary>
    /// <param name="poly">The polygon in (u, v) coordinates; its contours are consumed.</param>
    /// <param name="mesh">The mesh that receives the triangles, in (u, v) coordinates.</param>
    /// <param name="srf">The surface.</param>
    /// <returns><see langword="true"/> unless some hole could not be bridged or no ear could be found.</returns>
    public static bool UvGridTriangulateInto(this SPolygon poly, SMesh mesh, SSurface srf)
    {
        var orig = new SEdgeList();
        poly.MakeEdgesInto(orig);
        var holes = new SEdgeList();

        poly.Normal = Vector.UnitZ;
        poly.FixContourDirections();

        // Build a rectangular grid, with adaptive spacing.
        var li = new List<double> { 0.0 };
        srf.MakeTriangulationGridInto(li, 0, 1, swapped: true);
        var lj = new List<double> { 0.0 };
        srf.MakeTriangulationGridInto(lj, 0, 1, swapped: false);

        double[] v4 = { 0.0, 0.25, 0.5, 0.75, 1.0 };
        // force 2nd order grid to have at least 4 segments in each direction
        if (li.Count < 5 && srf.DegM > 1) li = v4.ToList();
        if (lj.Count < 5 && srf.DegN > 1) lj = v4.ToList();

        if (li.Count > 3 && lj.Count > 3)
        {
            // Quads outside or crossing the polygon are discarded; the others become two
            // triangles and are cut out of the polygon.
            var bottom = new bool[lj.Count];
            for (int i = 1; i < li.Count - 1; i++)
            {
                bool prevFlag = false;
                for (int j = 1; j < lj.Count - 1; j++)
                {
                    bool thisFlag = true;
                    double us = li[i], uf = li[i + 1], vs = lj[j], vf = lj[j + 1];

                    Vector a = new(us, vs, 0), b = new(us, vf, 0), c = new(uf, vf, 0), d = new(uf, vs, 0);

                    if (i == li.Count - 2 || j == lj.Count - 2 ||
                        orig.AnyEdgeCrossings(a, b) > 0 || orig.AnyEdgeCrossings(b, c) > 0 ||
                        orig.AnyEdgeCrossings(c, d) > 0 || orig.AnyEdgeCrossings(d, a) > 0)
                    {
                        thisFlag = false;
                    }

                    // There's no intersections, so it doesn't matter which point we test.
                    if (!poly.ContainsPoint(a)) thisFlag = false;

                    if (thisFlag)
                    {
                        srf.TangentsAt(us, vs, out Vector tu, out Vector tv);
                        if (tu.Dot(tv) < Eps.Length)
                        {
                            // Split "the other way" if angle > 90
                            mesh.AddTriangle(new STriangle(a, b, c));
                            mesh.AddTriangle(new STriangle(a, c, d));
                        }
                        else
                        {
                            mesh.AddTriangle(new STriangle(a, b, d));
                            mesh.AddTriangle(new STriangle(b, c, d));
                        }
                        if (!prevFlag) holes.AddEdge(d, a); // add our own left edge
                        if (!bottom[j]) holes.AddEdge(a, b); // add our own bottom edge
                    }
                    else
                    {
                        if (prevFlag) holes.AddEdge(a, d); // our left neighbor's right edge
                        if (bottom[j]) holes.AddEdge(b, a); // our bottom neighbor's top edge
                    }
                    prevFlag = thisFlag;
                    bottom[j] = thisFlag;
                }
            }

            // Because no duplicate edges were created we do not need to cull them.
            var hp = new SPolygon();
            holes.AssemblePolygon(hp, keepDir: true);
            poly.L.AddRange(hp.L);
        }
        return poly.UvTriangulateInto(mesh, srf);
    }

    /// <summary>Triangulate a planar polygon in 3D (SPolygon::TriangulateInto): map it into
    /// its own plane, ear-clip, and map back.</summary>
    /// <param name="poly">The polygon; if its <see cref="SPolygon.Normal"/> is zero, it is computed.</param>
    /// <param name="m">The mesh that receives the triangles.</param>
    /// <param name="meta">The face id and color of the triangles.</param>
    /// <returns><see langword="true"/> unless some hole could not be bridged or no ear could be found.</returns>
    public static bool TriangulateInto(this SPolygon poly, SMesh m, STriMeta meta = default)
    {
        Vector n = poly.Normal;
        if (n.Equals(Vector.Zero)) n = poly.ComputeNormal();
        Vector u = n.Normal(0), v = n.Normal(1);

        SPolygon p = poly.InverseTransform(u, v, n);
        SSurface srf = SSurface.FromPlane(Vector.Zero, Vector.UnitX, Vector.UnitY);
        var pm = new SMesh();
        bool ok = p.UvTriangulateInto(pm, srf);
        foreach (STriangle st in pm.L)
        {
            STriangle t = st.Transform(u, v, n);
            t.Meta = meta;
            m.AddTriangle(t);
        }
        return ok;
    }

    /// <summary>Map a uv mesh onto the surface.</summary>
    /// <param name="uv">The mesh in (u, v) coordinates; the x and y of each vertex are u and v.</param>
    /// <param name="srf">The surface.</param>
    /// <param name="xyz">The mesh that receives the mapped triangles, with per-vertex surface normals.</param>
    /// <param name="meta">The face id and color of the triangles.</param>
    public static void MapUvMeshInto(SMesh uv, SSurface srf, SMesh xyz, STriMeta meta)
    {
        foreach (STriangle t in uv.L)
        {
            var tr = new STriangle(srf.PointAt(t.A.X, t.A.Y), srf.PointAt(t.B.X, t.B.Y), srf.PointAt(t.C.X, t.C.Y))
            {
                Meta = meta,
                An = srf.NormalAt(t.A.X, t.A.Y).WithMagnitude(1),
                Bn = srf.NormalAt(t.B.X, t.B.Y).WithMagnitude(1),
                Cn = srf.NormalAt(t.C.X, t.C.Y).WithMagnitude(1),
            };
            xyz.AddTriangle(tr);
        }
    }
}
