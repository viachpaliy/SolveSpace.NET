using SolveSpace.Geometry;

namespace SolveSpace.Surfaces;

/// <summary>A triangle mesh (src/polygon.h, src/mesh.cpp).</summary>
public sealed class SMesh
{
    /// <summary>The triangles.</summary>
    public List<STriangle> L = new();

    /// <summary>The number of triangles.</summary>
    public int Count => L.Count;
    /// <summary><see langword="true"/> if the mesh has no triangles.</summary>
    public bool IsEmpty => L.Count == 0;
    /// <summary>Removes all triangles.</summary>
    public void Clear() => L.Clear();

    /// <summary>Appends a triangle (not a copy).</summary>
    /// <param name="st">The triangle.</param>
    public void AddTriangle(STriangle st) => L.Add(st);

    /// <summary>Appends a triangle with the given vertices, in that order.</summary>
    /// <param name="meta">The face id and color.</param>
    /// <param name="a">The first vertex.</param>
    /// <param name="b">The second vertex.</param>
    /// <param name="c">The third vertex.</param>
    public void AddTriangle(STriMeta meta, Vector a, Vector b, Vector c) =>
        L.Add(STriangle.From(meta, a, b, c));

    /// <summary>Add with the winding chosen so the normal points along n; degenerate
    /// triangles are dropped.</summary>
    /// <param name="meta">The face id and color.</param>
    /// <param name="n">The desired normal direction.</param>
    /// <param name="a">The first vertex.</param>
    /// <param name="b">The second vertex.</param>
    /// <param name="c">The third vertex.</param>
    public void AddTriangle(STriMeta meta, Vector n, Vector a, Vector b, Vector c)
    {
        Vector np = b.Minus(a).Cross(c.Minus(b));
        if (np.Magnitude() < 1e-10) return;
        if (np.Dot(n) > 0) AddTriangle(meta, a, b, c);
        else AddTriangle(meta, c, b, a);
    }

    /// <summary>The bounding box of all vertices.</summary>
    /// <param name="vmax">The maximum corner.</param>
    /// <param name="vmin">The minimum corner.</param>
    public void GetBounding(out Vector vmax, out Vector vmin)
    {
        vmin = new Vector(Eps.VeryPositive, Eps.VeryPositive, Eps.VeryPositive);
        vmax = new Vector(Eps.VeryNegative, Eps.VeryNegative, Eps.VeryNegative);
        foreach (STriangle st in L)
        {
            (vmax, vmin) = Vector.MakeMaxMin(st.A, vmax, vmin);
            (vmax, vmin) = Vector.MakeMaxMin(st.B, vmax, vmin);
            (vmax, vmin) = Vector.MakeMaxMin(st.C, vmax, vmin);
        }
    }

    /// <summary>Appends copies of the triangles of <paramref name="a"/>.</summary>
    public void MakeFromCopyOf(SMesh a)
    {
        foreach (STriangle t in a.L) AddTriangle(t.Clone());
    }

    /// <summary>Appends copies of the triangles of both meshes, without any Boolean operation.</summary>
    public void MakeFromAssemblyOf(SMesh a, SMesh b)
    {
        MakeFromCopyOf(a);
        MakeFromCopyOf(b);
    }

    /// <summary>Scale, rotate and translate a copy of a; a negative scale mirrors, so each
    /// triangle is flipped to keep a closed mesh right side out.</summary>
    /// <param name="a">The source mesh.</param>
    /// <param name="trans">The translation, applied last.</param>
    /// <param name="q">The rotation.</param>
    /// <param name="scale">The scale factor, applied first; negative to mirror.</param>
    public void MakeFromTransformationOf(SMesh a, Vector trans, Quaternion q, double scale)
    {
        foreach (STriangle tr in a.L)
        {
            STriangle tt = tr.Clone();
            tt.A = tt.A.ScaledBy(scale);
            tt.B = tt.B.ScaledBy(scale);
            tt.C = tt.C.ScaledBy(scale);
            if (scale < 0) (tt.A, tt.B) = (tt.B, tt.A);
            tt.A = q.Rotate(tt.A).Plus(trans);
            tt.B = q.Rotate(tt.B).Plus(trans);
            tt.C = q.Rotate(tt.C).Plus(trans);
            AddTriangle(tt);
        }
    }

    /// <summary>Removes triangles with (near-)zero area.</summary>
    public void RemoveDegenerateTriangles() => L.RemoveAll(t => t.IsDegenerate());

    /// <summary>Volume enclosed by a closed mesh with outward normals, by integrating each
    /// triangle's projection down to the plane z = 0 (SMesh::CalculateVolume).</summary>
    public double CalculateVolume()
    {
        double vol = 0;
        foreach (STriangle tr0 in L)
        {
            STriangle tr = tr0.Clone();
            // Translate to place vertex A at (x, y, 0)
            Vector trans = new(tr.A.X, tr.A.Y, 0);
            tr.A = tr.A.Minus(trans);
            tr.B = tr.B.Minus(trans);
            tr.C = tr.C.Minus(trans);

            // Rotate to place vertex B on the y-axis. Depending on whether the triangle is
            // CW or CCW, C is either to the right or to the left of the y-axis.
            Vector u = new Vector(-tr.B.Y, tr.B.X, 0).WithMagnitude(1);
            Vector v = new Vector(tr.B.X, tr.B.Y, 0).WithMagnitude(1);
            Vector n = Vector.UnitZ;

            tr.A = tr.A.DotInToCsys(u, v, n);
            tr.B = tr.B.DotInToCsys(u, v, n);
            tr.C = tr.C.DotInToCsys(u, v, n);

            n = tr.Normal().WithMagnitude(1);
            // Triangles on edge don't contribute
            if (Math.Abs(n.Z) < Eps.Length) continue;

            // The plane has equation p dot n = a dot n, so z = A*x + B*y + C
            double d = tr.A.Dot(n);
            double A = -n.X / n.Z, B = -n.Y / n.Z, C = d / n.Z;

            double mac = tr.C.Y / tr.C.X, mbc = (tr.C.Y - tr.B.Y) / tr.C.X;
            double xc = tr.C.X, yb = tr.B.Y;

            // int(int(A*x + B*y + C, y=mac*x..(mbc*x + yb)), x=0..xc)
            double integral =
                (1.0 / 3) * (A * (mbc - mac) + (1.0 / 2) * B * (mbc * mbc - mac * mac)) * (xc * xc * xc) +
                (1.0 / 2) * (A * yb + B * yb * mbc + C * (mbc - mac)) * xc * xc +
                C * yb * xc +
                (1.0 / 2) * B * yb * yb * xc;

            if (!double.IsNaN(integral)) vol += integral;
        }
        return vol;
    }

    /// <summary>Volume by summing signed tetrahedra from the origin; simpler and robust for
    /// closed meshes.</summary>
    public double CalculateVolumeByTetrahedra() => L.Sum(t => t.SignedVolume());

    /// <summary>The total area of all triangles.</summary>
    public double CalculateSurfaceArea() => L.Sum(t => t.Area());

    /// <summary>The total area of the triangles that belong to the given faces.</summary>
    /// <param name="faces">The face ids to include.</param>
    public double CalculateSurfaceArea(IEnumerable<uint> faces)
    {
        var set = new HashSet<uint>(faces);
        return L.Where(t => set.Contains(t.Meta.Face)).Sum(t => t.Area());
    }

    /// <summary>The center of mass of the solid enclosed by a closed mesh with outward normals.</summary>
    public Vector GetCenterOfMass()
    {
        Vector center = Vector.Zero;
        double vol = 0.0;
        foreach (STriangle tr in L)
        {
            double tvol = tr.SignedVolume();
            center = center.Plus(tr.A.Plus(tr.B.Plus(tr.C)).ScaledBy(tvol / 4.0));
            vol += tvol;
        }
        return center.ScaledBy(1.0 / vol);
    }

    /// <summary>The face of the frontmost triangle hit by a ray (front faces only), or 0.</summary>
    /// <param name="rayPoint">The origin of the ray.</param>
    /// <param name="rayDir">The direction of the ray.</param>
    public uint FirstIntersectionWith(Vector rayPoint, Vector rayDir)
    {
        uint face = 0;
        double faceT = Eps.VeryNegative;
        foreach (STriangle tr in L)
        {
            if (tr.Meta.Face == 0) continue;
            if (!tr.Raytrace(rayPoint, rayDir, out double t, out _)) continue;
            if (t > faceT)
            {
                face = tr.Meta.Face;
                faceT = t;
            }
        }
        return face;
    }

    /// <summary>Reverses the orientation of every triangle.</summary>
    public void FlipNormals()
    {
        foreach (STriangle t in L) t.FlipNormal();
    }

    /// <summary>
    /// Count edges not shared by exactly one other triangle running the opposite way. Zero
    /// for a closed, consistently oriented (watertight) mesh with matching vertices.
    /// </summary>
    /// <param name="tol">The grid size used to match vertices.</param>
    public int CountNakedEdges(double tol = 1e-5)
    {
        (long, long, long) Key(Vector v) =>
            ((long)Math.Round(v.X / tol), (long)Math.Round(v.Y / tol), (long)Math.Round(v.Z / tol));

        var count = new Dictionary<((long, long, long), (long, long, long)), int>();
        void AddEdge(Vector a, Vector b)
        {
            var ka = Key(a);
            var kb = Key(b);
            if (ka == kb) return;
            // A directed edge a->b cancels a directed edge b->a.
            if (count.TryGetValue((kb, ka), out int n) && n > 0)
            {
                count[(kb, ka)] = n - 1;
            }
            else
            {
                count[(ka, kb)] = count.GetValueOrDefault((ka, kb)) + 1;
            }
        }

        foreach (STriangle t in L)
        {
            AddEdge(t.A, t.B);
            AddEdge(t.B, t.C);
            AddEdge(t.C, t.A);
        }
        return count.Values.Sum();
    }

    /// <summary>Write as ASCII STL.</summary>
    /// <param name="w">The writer to write to.</param>
    /// <param name="name">The name of the solid in the file.</param>
    public void WriteStl(TextWriter w, string name = "solvespace")
    {
        var ci = System.Globalization.CultureInfo.InvariantCulture;
        w.WriteLine($"solid {name}");
        foreach (STriangle t in L)
        {
            Vector n = t.Normal().WithMagnitude(1);
            w.WriteLine(string.Format(ci, "facet normal {0:E6} {1:E6} {2:E6}", n.X, n.Y, n.Z));
            w.WriteLine("  outer loop");
            foreach (Vector v in new[] { t.A, t.B, t.C })
                w.WriteLine(string.Format(ci, "    vertex {0:E6} {1:E6} {2:E6}", v.X, v.Y, v.Z));
            w.WriteLine("  endloop");
            w.WriteLine("endfacet");
        }
        w.WriteLine($"endsolid {name}");
    }
}
