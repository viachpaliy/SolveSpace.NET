using SolveSpace.Geometry;

namespace SolveSpace.Sketch;

/// <summary>A list of points, compared within <see cref="Eps.Length"/> (src/polygon.cpp).</summary>
public sealed class SPointList
{
    /// <summary>The points.</summary>
    public readonly List<SPoint> L = new();

    /// <summary>The number of points.</summary>
    public int Count => L.Count;
    /// <summary>Removes all points.</summary>
    public void Clear() => L.Clear();

    /// <summary>Tests whether a point within <see cref="Eps.Length"/> of <paramref name="pt"/> is in the list.</summary>
    public bool ContainsPoint(Vector pt) => IndexForPoint(pt) >= 0;

    /// <summary>The index of the first point within <see cref="Eps.Length"/> of <paramref name="pt"/>, or -1.</summary>
    public int IndexForPoint(Vector pt)
    {
        for (int i = 0; i < L.Count; i++)
        {
            if (pt.Equals(L[i].P)) return i;
        }
        return -1;
    }

    /// <summary>Count occurrences: increments the tag of an existing point, or adds it with
    /// tag 1.</summary>
    /// <param name="pt">The point to count.</param>
    public void IncrementTagFor(Vector pt)
    {
        foreach (SPoint p in L)
        {
            if (pt.Equals(p.P))
            {
                p.Tag++;
                return;
            }
        }
        L.Add(new SPoint(pt) { Tag = 1 });
    }

    /// <summary>Appends a point, even if an equal one is already in the list.</summary>
    public void Add(Vector pt) => L.Add(new SPoint(pt));
}
