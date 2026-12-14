using System.Collections;

namespace SolveSpace.Shells;

/// <summary>An object identified within its list by a handle (hSCurve, hSSurface).</summary>
public interface IHandled
{
    /// <summary>The handle; 0 means none.</summary>
    uint H { get; set; }
}

/// <summary>
/// A list of objects kept sorted by handle, with lookup by handle (SolveSpace's IdList).
/// New handles are one more than the largest in use, so they start at 1.
/// </summary>
/// <typeparam name="T">The type of the items.</typeparam>
public sealed class IdList<T> : IReadOnlyList<T> where T : class, IHandled
{
    private readonly List<T> items = new();
    private readonly Dictionary<uint, T> byId = new();

    /// <summary>The number of items.</summary>
    public int Count => items.Count;
    /// <summary>The item at position <paramref name="index"/> in handle order.</summary>
    public T this[int index] => items[index];
    /// <summary><see langword="true"/> if the list has no items.</summary>
    public bool IsEmpty => items.Count == 0;

    /// <summary>The largest handle in use, or 0 for an empty list.</summary>
    public uint MaximumId => items.Count == 0 ? 0 : items[^1].H;

    /// <summary>Give t the next free handle and add it.</summary>
    /// <param name="t">The item; its handle is overwritten.</param>
    /// <returns>The new handle.</returns>
    public uint AddAndAssignId(T t)
    {
        t.H = MaximumId + 1;
        Add(t);
        return t.H;
    }

    /// <summary>Add t, keeping its handle, which must not be in use.</summary>
    /// <param name="t">The item.</param>
    /// <exception cref="InvalidOperationException">The handle of <paramref name="t"/> is already in use.</exception>
    public void Add(T t)
    {
        if (byId.ContainsKey(t.H)) throw new InvalidOperationException($"Handle {t.H} is already in use.");
        if (items.Count == 0 || items[^1].H < t.H)
        {
            items.Add(t);
        }
        else
        {
            int i = items.FindIndex(x => x.H > t.H);
            items.Insert(i, t);
        }
        byId[t.H] = t;
    }

    /// <summary>The item with handle <paramref name="h"/>.</summary>
    /// <exception cref="KeyNotFoundException">No item has that handle.</exception>
    public T FindById(uint h) =>
        byId.TryGetValue(h, out T? t) ? t : throw new KeyNotFoundException($"No item with handle {h}.");

    /// <summary>The item with handle <paramref name="h"/>, or <see langword="null"/> if there is none.</summary>
    public T? FindByIdNoOops(uint h) => byId.TryGetValue(h, out T? t) ? t : null;

    /// <summary>Removes all items that match the predicate; the other items keep their handles.</summary>
    /// <param name="match">The condition for removal.</param>
    /// <returns>The number of items removed.</returns>
    public int RemoveAll(Predicate<T> match)
    {
        int n = items.RemoveAll(match);
        if (n > 0)
        {
            byId.Clear();
            foreach (T t in items) byId[t.H] = t;
        }
        return n;
    }

    /// <summary>Removes all items.</summary>
    public void Clear()
    {
        items.Clear();
        byId.Clear();
    }

    /// <summary>Enumerates the items in handle order.</summary>
    public IEnumerator<T> GetEnumerator() => items.GetEnumerator();
    IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
}
