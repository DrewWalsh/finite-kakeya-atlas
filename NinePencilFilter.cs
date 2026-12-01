using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
using System.Numerics;
using System.Text.Json;

public sealed class NinePencilFilter
{
    public sealed class Plane
    {
        public int[] space { get; set; }
        public int[] values { get; set; }
    }

    private const int Q = 128;
    private readonly byte[] mul = new byte[Q * Q], inverse = new byte[Q], power = new byte[Q * Q];
    private readonly byte[, ] normalize = new byte[4, Q];
    private readonly ulong[, ] low = new ulong[4, Q], high = new ulong[4, Q];
    private readonly int[] tests =
    {
        11,
        13,
        19,
        21
    };
    private readonly int[][] submasks = new int[128][];
    private readonly Plane[] planes;
    private NinePencilFilter(string planeFile)
    {
        planes = JsonSerializer.Deserialize<Plane[]>(File.ReadAllText(planeFile));
        if (planes.Length != 93)
            throw new Exception("Expected 93 normalized planes");
        for (int a = 0; a < Q; a++)
        {
            for (int b = 0; b < Q; b++)
            {
                int x = a, y = b, p = 0;
                while (y != 0)
                {
                    if ((y & 1) != 0)
                        p ^= x;
                    y >>= 1;
                    x <<= 1;
                    if ((x & 128) != 0)
                        x ^= 193;
                }

                mul[(a << 7) + b] = (byte)p;
                if (p == 1)
                    inverse[a] = (byte)b;
            }

            for (int e = 0, x = 1; e < Q; e++)
            {
                power[(e << 7) + a] = (byte)x;
                x = mul[(a << 7) + x];
            }
        }

        for (int e = 0; e < 128; e++)
            submasks[e] = Enumerable.Range(0, e + 1).Where(x => (x & e) == x).ToArray();
        for (int t = 0; t < 4; t++)
        {
            for (int a = 1; a < Q; a++)
                normalize[t, a] = power[(((127 - 109 * tests[t] % 127) % 127) << 7) + a];
            for (int i = 0; i < planes.Length; i++)
            {
                int v = planes[i].values[t];
                if (i < 64)
                    low[t, v] |= 1ul << i;
                else
                    high[t, v] |= 1ul << (i - 64);
            }
        }
    }

    // Rank over the field and, for rank eight, the one-dimensional nullspace.
    private int Relation(int[] d, int e, Span<byte> result)
    {
        int[] indices = submasks[e];
        Span<byte> rows = stackalloc byte[16 * 9];
        int stride = 9, n = indices.Length;
        for (int i = 0; i < n; i++)
        {
            int k = indices[i];
            int offset = i * stride;
            for (int j = 0; j < 8; j++)
                rows[offset + j] = power[(k << 7) + d[j]];
            rows[offset + 8] = (byte)(k == e ? 1 : 0);
        }

        int rank = 0, pivots = 0;
        Span<int> columns = stackalloc int[9];
        for (int j = 0; j < 9 && rank < n; j++)
        {
            int a = rank;
            while (a < n && rows[a * stride + j] == 0)
                a++;
            if (a == n)
                continue;
            int top = rank * stride, other = a * stride;
            if (a != rank)
                for (int c = j; c < 9; c++)
                {
                    byte tmp = rows[top + c];
                    rows[top + c] = rows[other + c];
                    rows[other + c] = tmp;
                }

            int inv = inverse[rows[top + j]];
            for (int c = j + 1; c < 9; c++)
                rows[top + c] = mul[(inv << 7) + rows[top + c]];
            rows[top + j] = 1;
            for (int i = rank + 1; i < n; i++)
            {
                int loc = i * stride, scale = rows[loc + j] << 7;
                if (scale == 0)
                    continue;
                for (int c = j + 1; c < 9; c++)
                    rows[loc + c] ^= mul[scale + rows[top + c]];
                rows[loc + j] = 0;
            }

            columns[rank++] = j;
            pivots |= 1 << j;
        }

        if (rank == 8 && result.Length != 0)
        {
            result.Clear();
            int free = BitOperations.TrailingZeroCount((uint)(511 ^ pivots));
            result[free] = 1;
            for (int i = 7; i >= 0; i--)
            {
                int j = columns[i], val = 0;
                for (int c = j + 1; c < 9; c++)
                    val ^= mul[(rows[i * 9 + c] << 7) + result[c]];
                result[j] = (byte)val;
            }
        }

        return rank;
    }

    // For each candidate normal plane on the anchor ray, intersect bitsets of the
    // normalized planes allowed by the four cubic coefficient relations on each other ray.
    private int Feasible(int[] d, byte[] ranks)
    {
        Span<byte> baseValues = stackalloc byte[9];
        if (Relation(d, 7, baseValues) != 8 || baseValues.Contains((byte)0))
            throw new Exception("Vandermonde");
        Span<byte> values = stackalloc byte[36];
        values.Clear();
        for (int t = 0; t < 4; t++)
        {
            var current = values.Slice(t * 9, 9);
            ranks[t] = (byte)Relation(d, tests[t], current);
            if (ranks[t] < 8)
                continue; // Defer all higher-dimensional relations to the exact solver.
            if (t >= 2 && current.Contains((byte)0))
                return 0; // No normal plane has a zero coefficient at 19 or 21.
            for (int i = 0; i < 9; i++)
                current[i] = mul[(current[i] << 7) + normalize[t, baseValues[i]]];
        }

        // Choose an anchor ray on as many nonzero one-dimensional relations as possible.
        int anchor = 0, best = -1;
        for (int i = 0; i < 9; i++)
        {
            int weight = 0;
            for (int t = 0; t < 4; t++)
                if (ranks[t] == 8 && values[t * 9 + i] != 0)
                    weight++;
            if (weight > best)
            {
                anchor = i;
                best = weight;
            }
        }

        Span<byte> ratios = stackalloc byte[4];
        int candidates = 0;
        foreach (var shape in planes)
        {
            bool ok = true;
            int active = 0;
            for (int t = 0; t < 4; t++)
            {
                if (ranks[t] != 8)
                    continue;
                int b = values[t * 9 + anchor];
                if (b == 0)
                {
                    if (shape.values[t] != 0)
                    {
                        ok = false;
                        break;
                    }

                    continue;
                }

                active |= 1 << t;
                ratios[t] = mul[(shape.values[t] << 7) + inverse[b]];
            }

            if (!ok)
                continue;
            for (int i = 0; i < 9 && ok; i++)
            {
                if (i == anchor)
                    continue;
                ulong lo = ulong.MaxValue, hi = (1ul << 29) - 1;
                for (int t = 0; t < 4; t++)
                {
                    if (ranks[t] != 8)
                        continue;
                    int v = values[t * 9 + i];
                    if ((active & (1 << t)) != 0)
                        v = mul[(ratios[t] << 7) + v];
                    else if (v != 0)
                        continue;
                    lo &= low[t, v];
                    hi &= high[t, v];
                    if ((lo | hi) == 0)
                    {
                        ok = false;
                        break;
                    }
                }
            }

            if (ok)
                candidates++;
        }

        return candidates;
    }

    public static void Run(string planeFile, string sets, string resultFile)
    {
        var search = new NinePencilFilter(planeFile);
        using var file = new BinaryReader(File.OpenRead(sets));
        if (file.ReadInt32() != 128 || file.ReadInt32() != 9)
            throw new Exception("Bad input");
        int length = file.ReadInt32(), kept = 0, ambiguous = 0;
        var hist = new SortedDictionary<int, int>();
        using (var writer = new BinaryWriter(File.Create(resultFile + ".tmp")))
        {
            for (int index = 0; index < length; index++)
            {
                var bytes = file.ReadBytes(9);
                int group = file.ReadUInt16();
                int[] d = Array.ConvertAll(bytes, Convert.ToInt32);
                if (d[8] != Q)
                    throw new Exception("Missing infinite ray");
                int rank27 = search.Relation(d, 27, Span<byte>.Empty), rank43 = search.Relation(d, 43, Span<byte>.Empty);
                var ranks = new byte[4];
                int allowed = search.Feasible(d, ranks);
                int tag = rank27 + 16 * rank43;
                hist.TryGetValue(tag, out int count);
                hist[tag] = count + 1;
                if (allowed > 0)
                    kept++;
                if (rank27 < 9 || rank43 < 9)
                    ambiguous++;
                if (allowed > 0 || rank27 < 9 || rank43 < 9)
                {
                    writer.Write(bytes);
                    writer.Write((ushort)group);
                    writer.Write((byte)rank27);
                    writer.Write((byte)rank43);
                    writer.Write((byte)allowed);
                    writer.Write(ranks);
                }

                if (index % 200000 == 199999)
                    Console.WriteLine($"{index + 1} pencils, {kept} with possible affine normals, {ambiguous} with a surviving quartic relation");
            }
        }

        File.Move(resultFile + ".tmp", resultFile, true);
        Console.WriteLine(JsonSerializer.Serialize(new { length, kept, ambiguous, hist }));
    }
}
