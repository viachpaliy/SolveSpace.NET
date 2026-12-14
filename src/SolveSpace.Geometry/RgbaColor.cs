namespace SolveSpace.Geometry;

/// <summary>An 8-bit-per-channel RGBA color (src/dsc.h).</summary>
/// <param name="Red">The red channel, 0..255.</param>
/// <param name="Green">The green channel, 0..255.</param>
/// <param name="Blue">The blue channel, 0..255.</param>
/// <param name="Alpha">The alpha (opacity) channel, 0..255; 255 is opaque.</param>
public readonly record struct RgbaColor(byte Red, byte Green, byte Blue, byte Alpha = 255)
{
    /// <summary>The red channel as a float in [0, 1].</summary>
    public float RedF => Red / 255.0f;
    /// <summary>The green channel as a float in [0, 1].</summary>
    public float GreenF => Green / 255.0f;
    /// <summary>The blue channel as a float in [0, 1].</summary>
    public float BlueF => Blue / 255.0f;
    /// <summary>The alpha channel as a float in [0, 1].</summary>
    public float AlphaF => Alpha / 255.0f;

    /// <summary><see langword="true"/> for a fully transparent color, which SolveSpace uses as "no color".</summary>
    public bool IsEmpty => Alpha == 0;

    /// <summary>Creates a color from integer channels in 0..255.</summary>
    /// <param name="r">Red.</param>
    /// <param name="g">Green.</param>
    /// <param name="b">Blue.</param>
    /// <param name="a">Alpha; 255 is opaque.</param>
    public static RgbaColor From(int r, int g, int b, int a = 255) =>
        new((byte)r, (byte)g, (byte)b, (byte)a);

    /// <summary>Creates a color from float channels in [0, 1].</summary>
    /// <param name="r">Red.</param>
    /// <param name="g">Green.</param>
    /// <param name="b">Blue.</param>
    /// <param name="a">Alpha; 1 is opaque.</param>
    public static RgbaColor FromFloat(float r, float g, float b, float a = 1.0f) =>
        From((int)(255.1f * r), (int)(255.1f * g), (int)(255.1f * b), (int)(255.1f * a));

    /// <summary>This color with a different alpha channel.</summary>
    /// <param name="newAlpha">The new alpha value, 0..255.</param>
    public RgbaColor WithAlpha(byte newAlpha) => this with { Alpha = newAlpha };

    /// <summary>Packed as SolveSpace stores it in files: R | G&lt;&lt;8 | B&lt;&lt;16 | (255-A)&lt;&lt;24.</summary>
    public uint ToPackedInt() =>
        Red | (uint)(Green << 8) | (uint)(Blue << 16) | (uint)((255 - Alpha) << 24);

    /// <summary>The inverse of <see cref="ToPackedInt"/>.</summary>
    /// <param name="rgba">A color packed as SolveSpace stores it in files.</param>
    public static RgbaColor FromPackedInt(uint rgba) => From(
        (int)(rgba & 0xff), (int)((rgba >> 8) & 0xff), (int)((rgba >> 16) & 0xff),
        (int)(255 - ((rgba >> 24) & 0xff)));

    /// <summary>Packed as 32-bit ARGB: B | G&lt;&lt;8 | R&lt;&lt;16 | A&lt;&lt;24.</summary>
    public uint ToArgb32() =>
        Blue | (uint)(Green << 8) | (uint)(Red << 16) | (uint)(Alpha << 24);
}
