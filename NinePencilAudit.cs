using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

// An independent implementation works in F[X]/P instead of evaluating the original matrices.
public sealed class NinePencilAudit
{
    private const int Order = 128;
    public sealed class Shape
    {
        public int[] values { get; set; }
    }

    private readonly int[, ] times = new int[Order, Order];
    private readonly int[] inverse = new int[Order];
    private readonly int[, ] powers = new int[Order, Order];
    private readonly int[] degrees =
    {
        11,
        13,
        19,
        21
    };
    private readonly int[][] masks = new int[128][];
    private readonly int[][] signatures;
    private readonly HashSet<uint>[] allowed = new HashSet<uint>[16];
    private NinePencilAudit(string filename)
    {
        // Form the unreduced product, then perform polynomial long division.
        for (int x = 0; x < Order; x++)
            for (int y = 0; y < Order; y++)
            {
                int polynomial = 0;
                for (int j = 0; j < 7; j++)
                    if ((y & (1 << j)) != 0)
                        polynomial ^= x << j;
                for (int k = 12; k >= 7; k--)
                    if ((polynomial & (1 << k)) != 0)
                        polynomial ^= 193 << (k - 7);
                times[x, y] = polynomial;
                if (polynomial == 1)
                    inverse[x] = y;
            }

        for (int z = 0; z < Order; z++)
        {
            powers[0, z] = 1;
            for (int i = 1; i < Order; i++)
                powers[i, z] = times[powers[i - 1, z], z];
        }

        for (int e = 0; e < Order; e++)
            masks[e] = Enumerable.Range(0, e).Where(k => (k & e) == k).ToArray();
        signatures = JsonSerializer.Deserialize<Shape[]>(File.ReadAllText(filename)).Select(s => s.values).ToArray();
        for (int mask = 0; mask < 16; mask++)
        {
            allowed[mask] = new HashSet<uint>();
            foreach (int[] s in signatures)
            {
                uint key = 0;
                for (int j = 0; j < 4; j++)
                    if ((mask & (1 << j)) != 0)
                        key = (key << 7) | (uint)s[j];
                allowed[mask].Add(key);
            }
        }
    }

    private int RemainderSystem(int e, int[] moment, Span<int> polynomial)
    {
        // Row i is the top coefficient of X^i v(X) modulo P, for degree(v)<8.
        Span<int> basis = stackalloc int[64];
        basis.Clear();
        int used = 0;
        foreach (int i in masks[e])
        {
            Span<int> row = stackalloc int[8];
            for (int j = 0; j < 8; j++)
                row[j] = moment[i + j];
            for (int k = 7; k >= 0; k--)
            {
                int value = row[k];
                if (value == 0)
                    continue;
                if ((used & (1 << k)) == 0)
                {
                    for (int j = 0; j <= k; j++)
                        basis[8 * k + j] = times[row[j], inverse[value]];
                    used |= 1 << k;
                    break;
                }

                for (int j = 0; j < k; j++)
                    row[j] ^= times[value, basis[8 * k + j]];
            }

            if (used == 255)
                return 8;
        }

        int rank = BitOperations.PopCount((uint)used);
        if (rank == 7 && polynomial.Length != 0)
        {
            polynomial.Clear();
            int free = BitOperations.TrailingZeroCount((uint)(255 ^ used));
            polynomial[free] = 1;
            for (int k = 0; k < 8; k++)
                if (k != free)
                {
                    int z = 0;
                    for (int j = 0; j < k; j++)
                        z ^= times[basis[8 * k + j], polynomial[j]];
                    polynomial[k] = z;
                }
        }

        return rank;
    }

    private bool Possible(byte[] d, out bool quartic)
    {
        Span<int> divisor = stackalloc int[9];
        divisor.Clear();
        divisor[0] = 1;
        for (int k = 0; k < 8; k++)
        {
            for (int j = k + 1; j > 0; j--)
                divisor[j] = divisor[j - 1] ^ times[divisor[j], d[k]];
            divisor[0] = times[divisor[0], d[k]];
        }

        int[] top = new int[51];
        top[7] = 1;
        for (int k = 8; k < top.Length; k++)
        {
            for (int j = 0; j < 8; j++)
                top[k] ^= times[divisor[j], top[k - 8 + j]];
        }

        quartic = RemainderSystem(27, top, Span<int>.Empty) < 8 || RemainderSystem(43, top, Span<int>.Empty) < 8;
        if (quartic)
            return true; // Never discard a pencil requiring a higher-degree analysis.
        Span<int> derivative = stackalloc int[8];
        for (int i = 0; i < 8; i++)
        {
            int a = d[i];
            int v = divisor[7];
            for (int k = 5; k >= 1; k -= 2)
                v = times[v, times[a, a]] ^ divisor[k];
            derivative[i] = v;
            if (v == 0)
                throw new Exception("Repeated direction");
        }

        // Normalize every cubic coefficient by the appropriate power of the seventh moment.
        // Rank-deficient cases stay eligible for the exact completion.
        Span<int> multiplier = stackalloc int[32];
        multiplier.Clear();
        int active = 0, forcedZero = 0;
        for (int j = 0; j < 4; j++)
        {
            int e = degrees[j];
            Span<int> v = stackalloc int[8];
            if (RemainderSystem(e, top, v) < 7)
                continue;
            int last = 0;
            for (int k = 0; k < 8; k++)
                last ^= times[v[k], top[e + k]];
            if (last == 0)
            {
                if (j >= 2)
                    return false;
                forcedZero |= 1 << j;
                continue;
            }

            active |= 1 << j;
            for (int n = 0; n < 8; n++)
            {
                int value = 0;
                for (int k = 7; k >= 0; k--)
                    value = times[value, d[n]] ^ v[k];
                if (j >= 2 && value == 0)
                    return false;
                // A_n=1/P'(d_n); multiply value/P' by A_n^(-e/7) and divide by w_infinity.
                int scalar = powers[(109 * e + 126) % 127, derivative[n]];
                multiplier[8 * j + n] = times[times[value, scalar], inverse[last]];
            }
        }

        foreach (int[] signature in signatures)
        {
            bool ok = true;
            for (int j = 0; j < 4; j++)
                if ((forcedZero & (1 << j)) != 0 && signature[j] != 0)
                    ok = false;
            for (int n = 0; n < 8 && ok; n++)
            {
                uint key = 0;
                for (int j = 0; j < 4; j++)
                    if ((active & (1 << j)) != 0)
                        key = (key << 7) | (uint)times[signature[j], multiplier[8 * j + n]];
                ok = allowed[active].Contains(key);
            }

            if (ok)
                return true;
        }

        return false;
    }

    public static void Run(string shapes, string directions, string output)
    {
        var audit = new NinePencilAudit(shapes);
        using var stream = new BinaryReader(File.OpenRead(directions));
        if (stream.ReadInt32() != 128 || stream.ReadInt32() != 9)
            throw new Exception("Unexpected plane");
        int n = stream.ReadInt32(), high = 0;
        var retained = new List<int[]>();
        for (int i = 0; i < n; i++)
        {
            var d = stream.ReadBytes(9);
            stream.ReadUInt16();
            if (audit.Possible(d, out bool quartic))
                retained.Add(Array.ConvertAll(d, Convert.ToInt32));
            if (quartic)
                high++;
        }

        File.WriteAllText(output, JsonSerializer.Serialize(retained));
        Console.WriteLine($"Remainder check over {n} pencils: {high} quartic relations, {retained.Count} pencils retained");
    }
}
