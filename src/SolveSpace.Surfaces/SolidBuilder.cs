using SolveSpace.Geometry;
using SolveSpace.Sketch;

namespace SolveSpace.Surfaces;

/// <summary>A surface patch of a solid, with the face id its triangles carry.</summary>
/// <param name="Surface">The exact surface.</param>
/// <param name="Face">The face id of the mesh triangles that approximate it.</param>
public sealed record SolidFace(SSurface Surface, uint Face);

/// <summary>A solid: its exact surfaces and a watertight triangle mesh with outward normals.</summary>
public sealed class Solid
{
    /// <summary>The exact surfaces of the solid (untrimmed side surfaces; the planar caps are only in the mesh).</summary>
    public List<SolidFace> Surfaces { get; } = new();
    /// <summary>The closed triangle mesh, with outward normals.</summary>
    public SMesh Mesh { get; } = new();

    /// <summary>The volume enclosed by the mesh.</summary>
    public double Volume => Mesh.CalculateVolumeByTetrahedra();
    /// <summary>The surface area of the mesh.</summary>
    public double SurfaceArea => Mesh.CalculateSurfaceArea();
}

/// <summary>
/// Build solids from planar regions bounded by Bezier loops, as SolveSpace's extrude and
/// lathe/revolve groups do (SShell::MakeFromExtrusionOf, MakeFromRevolutionOf). Each curve
/// sweeps out an exact rational surface; the surfaces are tessellated on grids that follow
/// the curves' own piecewise linearization, and the planar caps are ear-clipped, so the
/// mesh is watertight. Unlike SolveSpace there are no trim curves or Boolean operations:
/// the result is the mesh plus the untrimmed side surfaces.
/// </summary>
public static class SolidBuilder
{
    /// <summary>Orient the loops so outer loops run counter-clockwise about n and holes
    /// clockwise. SPolygon::FixContourDirections makes outer contours clockwise about the
    /// polygon's normal (positive in its trapezoid formula), so it is given -n.</summary>
    private static void FixLoopDirections(SBezierLoopSet sbls, Vector n, double chordTol)
    {
        SPolygon poly = sbls.MakePwl(chordTol);
        poly.Normal = n.Negated();
        poly.FixContourDirections();
        for (int i = 0; i < poly.L.Count; i++)
        {
            if (poly.L[i].Tag != 0) sbls.L[i].Reverse();
        }
    }

    /// <summary>The loop set's piecewise linear polygon, built from the same curve
    /// parameters that the side surfaces use, so that vertices match exactly.</summary>
    private static SPolygon PolygonFromLoops(SBezierLoopSet sbls, double chordTol)
    {
        var poly = new SPolygon();
        foreach (SBezierLoop loop in sbls.L)
        {
            SContour c = poly.AddEmptyContour();
            foreach (SBezier sb in loop.L)
            {
                List<double> ts = sb.MakePwlParams(chordTol);
                for (int k = 0; k < ts.Count - 1; k++) c.AddPoint(EvalCurve(sb, ts[k]));
            }
            c.AddPoint(c.L[0].P);
        }
        return poly;
    }

    // Use the exact control point at the ends, so that adjacent curves share vertices.
    private static Vector EvalCurve(SBezier sb, double t) =>
        t == 0 ? sb.Ctrl[0] : t == 1 ? sb.Ctrl[sb.Deg] : sb.PointAt(t);

    /// <summary>Tessellate a surface on the grid us x vs, triangles wound by tu x tv.</summary>
    private static void GridInto(SMesh m, SSurface srf, IReadOnlyList<double> us, IReadOnlyList<double> vs,
                                 Func<double, double, Vector> point, STriMeta meta)
    {
        var p = new Vector[us.Count, vs.Count];
        for (int i = 0; i < us.Count; i++)
            for (int j = 0; j < vs.Count; j++)
                p[i, j] = point(us[i], vs[j]);

        for (int i = 0; i < us.Count - 1; i++)
        {
            for (int j = 0; j < vs.Count - 1; j++)
            {
                Vector a = p[i, j], b = p[i + 1, j], c = p[i + 1, j + 1], d = p[i, j + 1];
                AddNonDegenerate(m, meta, a, b, c);
                AddNonDegenerate(m, meta, a, c, d);
            }
        }
    }

    private static void AddNonDegenerate(SMesh m, STriMeta meta, Vector a, Vector b, Vector c)
    {
        if (a.Equals(b) || b.Equals(c) || c.Equals(a)) return;
        m.AddTriangle(meta, a, b, c);
    }

    private static void CapInto(SMesh m, SPolygon poly, Vector outward, STriMeta meta)
    {
        var tris = new SMesh();
        SPolygon p = poly.Clone();
        p.Normal = outward.WithMagnitude(1);
        p.TriangulateInto(tris);
        foreach (STriangle t in tris.L) m.AddTriangle(meta, outward, t.A, t.B, t.C);
    }

    /// <summary>
    /// Extrude the closed coplanar curves of <paramref name="curves"/> from translation t0 to
    /// t1 (e.g. Vector.Zero to the extrusion vector).
    /// </summary>
    /// <param name="curves">The curves; they are copied, not modified.</param>
    /// <param name="t0">The translation of the bottom cap.</param>
    /// <param name="t1">The translation of the top cap.</param>
    /// <param name="chordTol">The chord tolerance for the mesh; 0 for the global default.</param>
    /// <param name="color">The color of the faces; gray by default.</param>
    /// <exception cref="ArgumentException">The curves do not form closed loops, or <paramref name="t0"/> equals <paramref name="t1"/>.</exception>
    public static Solid Extrude(SBezierList curves, Vector t0, Vector t1, double chordTol = 0,
                                RgbaColor? color = null)
    {
        if (chordTol == 0) chordTol = Tolerances.ChordTolMm;
        var sbl = new SBezierList(curves.L.Select(c => c.Clone()));
        var poly0 = new SPolygon();
        SBezierLoopSet sbls = SBezierLoopSet.From(sbl, poly0, chordTol, out bool allClosed, out SEdge? errorAt);
        if (!allClosed) throw new ArgumentException($"Curves do not form closed loops; open at {errorAt}.");
        return Extrude(sbls, t0, t1, chordTol, color);
    }

    /// <summary>
    /// Extrude the closed loops of <paramref name="sbls"/> from translation
    /// <paramref name="t0"/> to <paramref name="t1"/>. The loops may be reversed to orient the
    /// solid outwards.
    /// </summary>
    /// <param name="sbls">The loops.</param>
    /// <param name="t0">The translation of the bottom cap.</param>
    /// <param name="t1">The translation of the top cap.</param>
    /// <param name="chordTol">The chord tolerance for the mesh; 0 for the global default.</param>
    /// <param name="color">The color of the faces; gray by default.</param>
    /// <exception cref="ArgumentException"><paramref name="t0"/> equals <paramref name="t1"/>.</exception>
    public static Solid Extrude(SBezierLoopSet sbls, Vector t0, Vector t1, double chordTol = 0,
                                RgbaColor? color = null)
    {
        if (chordTol == 0) chordTol = Tolerances.ChordTolMm;
        Vector dir = t1.Minus(t0);
        if (dir.Magnitude() < Eps.Length) throw new ArgumentException("Zero-length extrusion.");

        // Make sure the extrusion goes the right way: outer loops CCW about the direction.
        FixLoopDirections(sbls, dir.WithMagnitude(1), chordTol);

        var solid = new Solid();
        RgbaColor col = color ?? RgbaColor.From(100, 100, 100);
        uint face = 1;

        SPolygon poly = PolygonFromLoops(sbls, chordTol);
        SPolygon bottom = Translate(poly, t0), top = Translate(poly, t1);
        CapInto(solid.Mesh, bottom, dir.Negated(), new STriMeta(face++, col));
        CapInto(solid.Mesh, top, dir, new STriMeta(face++, col));

        var vs = new[] { 0.0, 1.0 };
        foreach (SBezierLoop loop in sbls.L)
        {
            foreach (SBezier sb in loop.L)
            {
                SSurface srf = SSurface.FromExtrusionOf(sb, t0, t1);
                var meta = new STriMeta(face, col);
                srf.Face = face++;
                srf.Color = col;
                solid.Surfaces.Add(new SolidFace(srf, srf.Face));

                List<double> us = sb.MakePwlParams(chordTol);
                GridInto(solid.Mesh, srf, us, vs,
                         (u, v) => EvalCurve(sb, u).Plus(v == 0 ? t0 : t1), meta);
            }
        }
        return solid;
    }

    private static SPolygon Translate(SPolygon p, Vector t)
    {
        var r = new SPolygon { Normal = p.Normal };
        foreach (SContour c in p.L)
        {
            SContour rc = r.AddEmptyContour();
            foreach (SPoint pt in c.L) rc.AddPoint(pt.P.Plus(t));
        }
        return r;
    }

    /// <summary>
    /// Revolve the closed curves of <paramref name="curves"/> about the axis through
    /// <paramref name="axisPoint"/> by <paramref name="angle"/> radians (2*pi for a full
    /// lathe). The curves must lie in a plane containing the axis, on one side of it.
    /// </summary>
    /// <param name="curves">The curves; they are copied, not modified.</param>
    /// <param name="axisPoint">A point on the axis.</param>
    /// <param name="axis">The direction of the axis.</param>
    /// <param name="angle">The angle of revolution in radians; negative to revolve the other way.</param>
    /// <param name="chordTol">The chord tolerance for the mesh; 0 for the global default.</param>
    /// <param name="color">The color of the faces; gray by default.</param>
    /// <exception cref="ArgumentException">The curves do not form closed loops, or the profile lies on the axis.</exception>
    public static Solid Revolve(SBezierList curves, Vector axisPoint, Vector axis, double angle = 2 * Math.PI,
                                double chordTol = 0, RgbaColor? color = null)
    {
        if (chordTol == 0) chordTol = Tolerances.ChordTolMm;
        var sbl = new SBezierList(curves.L.Select(c => c.Clone()));
        var poly0 = new SPolygon();
        SBezierLoopSet sbls = SBezierLoopSet.From(sbl, poly0, chordTol, out bool allClosed, out SEdge? errorAt);
        if (!allClosed) throw new ArgumentException($"Curves do not form closed loops; open at {errorAt}.");
        return Revolve(sbls, axisPoint, axis, angle, chordTol, color);
    }

    /// <summary>
    /// Revolve the closed loops of <paramref name="sbls"/> about an axis. A partial revolution
    /// gets planar caps at both ends. The loops may be reversed to orient the solid outwards.
    /// </summary>
    /// <param name="sbls">The loops, in a plane containing the axis, on one side of it.</param>
    /// <param name="axisPoint">A point on the axis.</param>
    /// <param name="axis">The direction of the axis.</param>
    /// <param name="angle">The angle of revolution in radians; negative to revolve the other way.</param>
    /// <param name="chordTol">The chord tolerance for the mesh; 0 for the global default.</param>
    /// <param name="color">The color of the faces; gray by default.</param>
    /// <exception cref="ArgumentException">The profile lies on the axis.</exception>
    public static Solid Revolve(SBezierLoopSet sbls, Vector axisPoint, Vector axis, double angle = 2 * Math.PI,
                                double chordTol = 0, RgbaColor? color = null)
    {
        if (chordTol == 0) chordTol = Tolerances.ChordTolMm;
        axis = axis.WithMagnitude(1);
        bool full = Math.Abs(angle) >= 2 * Math.PI - 1e-9;
        if (angle < 0)
        {
            axis = axis.Negated();
            angle = -angle;
        }

        // The profile's plane normal, chosen along the direction of rotation.
        SPolygon poly0 = sbls.MakePwl(chordTol);
        Vector centroid = Vector.Zero;
        int count = 0;
        foreach (SContour c in poly0.L)
        {
            foreach (SPoint p in c.L)
            {
                centroid = centroid.Plus(p.P);
                count++;
            }
        }
        centroid = centroid.ScaledBy(1.0 / count);
        Vector radial = centroid.Minus(centroid.ClosestPointOnLine(axisPoint, axis));
        if (radial.Magnitude() < Eps.Length) throw new ArgumentException("Profile lies on the axis.");
        Vector rotDir = axis.Cross(radial).WithMagnitude(1);

        FixLoopDirections(sbls, rotDir, chordTol);

        var solid = new Solid();
        RgbaColor col = color ?? RgbaColor.From(100, 100, 100);
        uint face = 1;

        // Split the rotation into sections of at most 90 degrees; each section of each curve
        // is an exact rational surface.
        int sections = Math.Max(1, (int)Math.Ceiling(angle / (Math.PI / 2) - 1e-9));
        double dtheta = angle / sections;

        // Grid lines across the rotation: all patches share the same parameterization in v.
        double maxR = 0;
        foreach (SBezierLoop loop in sbls.L)
            foreach (SBezier sb in loop.L)
                for (int i = 0; i <= sb.Deg; i++)
                    maxR = Math.Max(maxR, sb.Ctrl[i].DistanceToLine(axisPoint, axis));
        SBezier arc = SBezier.ArcFrom(axisPoint, axis, axisPoint.Plus(radial.WithMagnitude(maxR)), dtheta);
        List<double> vs = arc.MakePwlParams(chordTol);

        foreach (SBezierLoop loop in sbls.L)
        {
            foreach (SBezier sb in loop.L)
            {
                List<double> us = sb.MakePwlParams(chordTol);
                for (int s = 0; s < sections; s++)
                {
                    double thetas = s * dtheta, thetaf = (s + 1) * dtheta;
                    SSurface srf = SSurface.FromRevolutionOf(sb, axisPoint, axis, thetas, thetaf);
                    srf.Face = face;
                    srf.Color = col;
                    solid.Surfaces.Add(new SolidFace(srf, face));

                    // Evaluate as the rotated curve point, so that seams between sections and
                    // with the caps match exactly at section boundaries.
                    double Theta(double v) => v == 0 ? thetas : v == 1 ? thetaf : double.NaN;
                    GridInto(solid.Mesh, srf, us, vs, (u, v) =>
                    {
                        double th = Theta(v);
                        Vector pc = EvalCurve(sb, u);
                        if (!double.IsNaN(th)) return pc.RotatedAbout(axisPoint, axis, th);
                        // Interior: the exact surface point.
                        return srf.PointAt(u, v);
                    }, new STriMeta(face, col));
                }
                face++;
            }
        }

        if (!full)
        {
            SPolygon poly = PolygonFromLoops(sbls, chordTol);
            CapInto(solid.Mesh, poly, rotDir.Negated(), new STriMeta(face++, col));

            var end = new SPolygon();
            foreach (SContour c in poly.L)
            {
                SContour ec = end.AddEmptyContour();
                foreach (SPoint p in c.L) ec.AddPoint(p.P.RotatedAbout(axisPoint, axis, angle));
            }
            Vector endDir = rotDir.RotatedAbout(axis, angle);
            CapInto(solid.Mesh, end, endDir, new STriMeta(face++, col));
        }

        // Points on the axis make degenerate slivers; drop them.
        solid.Mesh.L.RemoveAll(t => t.Normal().Magnitude() < 1e-12);
        return solid;
    }

    /// <summary>
    /// Tessellate one untrimmed surface over its whole (u, v) square, on an adaptive grid.
    /// </summary>
    /// <param name="srf">The surface.</param>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    /// <param name="meta">The face id and color of the triangles.</param>
    public static SMesh TessellateUntrimmed(SSurface srf, double chordTol = 0, STriMeta meta = default)
    {
        var us = new List<double> { 0.0 };
        srf.MakeTriangulationGridInto(us, 0, 1, swapped: true, chordTol: chordTol);
        var vs = new List<double> { 0.0 };
        srf.MakeTriangulationGridInto(vs, 0, 1, swapped: false, chordTol: chordTol);
        var m = new SMesh();
        GridInto(m, srf, us, vs, srf.PointAt, meta);
        return m;
    }

    /// <summary>
    /// Tessellate a surface trimmed by a polygon given in its (u, v) space
    /// (SPolygon::UvGridTriangulateInto), returning xyz triangles.
    /// </summary>
    /// <param name="srf">The surface.</param>
    /// <param name="uvPolygon">The trim polygon in (u, v) coordinates; it is not modified.</param>
    /// <param name="meta">The face id and color of the triangles.</param>
    public static SMesh TessellateTrimmed(SSurface srf, SPolygon uvPolygon, STriMeta meta = default)
    {
        var uv = new SMesh();
        SPolygon p = uvPolygon.Clone();
        if (srf.DegM == 1 && srf.DegN == 1) p.UvTriangulateInto(uv, srf);
        else p.UvGridTriangulateInto(uv, srf);
        var xyz = new SMesh();
        Triangulation.MapUvMeshInto(uv, srf, xyz, meta);
        return xyz;
    }
}
