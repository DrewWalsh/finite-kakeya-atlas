using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;

// Canonical five-point subconfigurations generate all larger sets in PG(1,q).
public sealed class NinePencilOrbits
{
    private readonly int q, h, size;
    private readonly byte[] mul, inv, triples;
    private readonly int[] choose2, choose3;
    private readonly List<int[]> five = new List<int[]>();
    private sealed class PairInfo
    {
        public int Class;
        public readonly List<byte[]> Inverses = new List<byte[]>();
    }

    private readonly PairInfo[] pair;
    private NinePencilOrbits(int modulus)
    {
        h = 0;
        for (int x = modulus; x > 1; x >>= 1)
            h++;
        q = 1 << h;
        if (q > 128 || q < 16)
            throw new ArgumentException("Orders 16 through 128 are supported");
        size = q + 1;
        mul = new byte[q * q];
        inv = new byte[q];
        pair = new PairInfo[q * q];
        for (int a = 0; a < q; a++)
            for (int b = 0; b < q; b++)
            {
                int x = a, y = b, p = 0;
                while (y != 0)
                {
                    if ((y & 1) != 0)
                        p ^= x;
                    y >>= 1;
                    x <<= 1;
                    if ((x & q) != 0)
                        x ^= modulus;
                }

                mul[a * q + b] = (byte)p;
                if (p == 1)
                    inv[a] = (byte)b;
            }

        if (inv.Skip(1).Any(x => x == 0))
            throw new ArgumentException("Field modulus is reducible");
        choose2 = Enumerable.Range(0, size).Select(x => x * (x - 1) / 2).ToArray();
        choose3 = Enumerable.Range(0, size).Select(x => x * (x - 1) * (x - 2) / 6).ToArray();
        triples = new byte[size * choose3[q] + size * choose2[q] + size * q];
        for (int a = 0; a < size; a++)
            for (int b = a + 1; b < size; b++)
                for (int c = b + 1; c < size; c++)
                {
                    int offset = Triple(a, b, c);
                    int scale = Divide(Bracket(c, a), Bracket(c, b));
                    for (int z = 0; z < size; z++)
                        triples[offset + z] = (byte)Normal(z, a, b, scale);
                }

        InitializeFive();
    }

    private int Product(int a, int b) => mul[a * q + b];
    private int Divide(int a, int b) => mul[a * q + inv[b]];
    private int Bracket(int a, int b) => a == q || b == q ? (a == b ? 0 : 1) : a ^ b;
    private int Normal(int z, int a, int b, int scale) => z == a ? q : Product(scale, Divide(Bracket(z, b), Bracket(z, a)));
    private int Triple(int a, int b, int c) => (a + choose2[b] + choose3[c]) * size;
    // An ordered triple fixes the projectivity. Store every inverse taking a normalized
    // pair back to its representative, including the possible field automorphisms.
    private void InitializeFive()
    {
        for (int u = 2; u < q; u++)
            for (int v = u + 1; v < q; v++)
            {
                if (pair[u * q + v] != null)
                    continue;
                int id = five.Count;
                int[] d =
                {
                    q,
                    0,
                    1,
                    u,
                    v
                };
                five.Add(d);
                foreach (int a in d)
                    foreach (int b in d)
                        foreach (int c in d)
                        {
                            if (a == b || a == c || b == c)
                                continue;
                            int scale = Divide(Bracket(c, a), Bracket(c, b));
                            var map = new byte[size];
                            for (int z = 0; z < size; z++)
                                map[z] = (byte)Normal(z, a, b, scale);
                            int[] rest = d.Where(z => z != a && z != b && z != c).ToArray();
                            for (int j = 0; j < h; j++)
                            {
                                int x = map[rest[0]], y = map[rest[1]];
                                var info = pair[x * q + y];
                                if (info == null)
                                {
                                    info = new PairInfo
                                    {
                                        Class = id
                                    };
                                    pair[x * q + y] = pair[y * q + x] = info;
                                }

                                if (info.Class != id)
                                    throw new Exception("Overlapping five-set orbits");
                                var inverse = new byte[size];
                                for (int z = 0; z < size; z++)
                                    inverse[map[z]] = (byte)z;
                                info.Inverses.Add(inverse);
                                for (int z = 0; z < size; z++)
                                    if (map[z] != q)
                                        map[z] = mul[map[z] * q + map[z]];
                            }
                        }
            }
    }

    private static void Sort(Span<byte> values)
    {
        for (int i = 1; i < values.Length; i++)
        {
            byte v = values[i];
            int j = i;
            while (j > 0 && values[j - 1] > v)
            {
                values[j] = values[j - 1];
                j--;
            }

            values[j] = v;
        }
    }

    // Minimize the five-set orbit followed by the sorted images of the remaining points.
    // Every map attaining this minimum takes the input to the same marked target.
    private ulong Canonical(Span<byte> d, out int count)
    {
        int n = d.Length, tail = n - 5;
        ulong best = ulong.MaxValue;
        int bestId = int.MaxValue;
        count = 0;
        Span<byte> extra = stackalloc byte[4];
        Span<byte> image = stackalloc byte[4];
        for (int i = 0; i < n - 4; i++)
            for (int j = i + 1; j < n - 3; j++)
                for (int k = j + 1; k < n - 2; k++)
                {
                    int off = Triple(d[i], d[j], d[k]);
                    int head = (1 << i) | (1 << j) | (1 << k);
                    for (int l = k + 1; l < n - 1; l++)
                        for (int m = l + 1; m < n; m++)
                        {
                            var info = pair[triples[off + d[l]] * q + triples[off + d[m]]];
                            if (info.Class > bestId)
                                continue;
                            int mask = head | (1 << l) | (1 << m), r = 0;
                            for (int x = 0; x < n; x++)
                                if (((1 << x) & mask) == 0)
                                    extra[r++] = triples[off + d[x]];
                            foreach (var inverse in info.Inverses)
                            {
                                for (int x = 0; x < tail; x++)
                                    image[x] = inverse[extra[x]];
                                Sort(image.Slice(0, tail));
                                ulong word = (ulong)info.Class;
                                for (int x = 0; x < tail; x++)
                                    word = (word << h) | image[x];
                                if (word < best)
                                {
                                    best = word;
                                    bestId = info.Class;
                                    count = 1;
                                }
                                else if (word == best)
                                    count++;
                            }
                        }
                }

        return best;
    }

    private byte[] Decode(ulong word, int n)
    {
        var d = new byte[n];
        for (int i = n - 1; i >= 5; i--)
        {
            d[i] = (byte)(word & (ulong)(q - 1));
            word >>= h;
        }

        for (int i = 0; i < 5; i++)
            d[i] = (byte)five[(int)word][i];
        Array.Sort(d);
        return d;
    }

    private static long Binomial(int n, int k)
    {
        long v = 1;
        for (int j = 1; j <= k; j++)
            v = checked(v * (n - j + 1)) / j;
        return v;
    }

    private void Run(string prefix, int maximum)
    {
        long group = (long)q * (q * q - 1) * h;
        var old = new Dictionary<ulong, int>();
        for (int i = 0; i < five.Count; i++)
        {
            int[] d = five[i];
            old[(ulong)i] = pair[d[3] * q + d[4]].Inverses.Count;
        }

        for (int n = 5; n <= maximum; n++)
        {
            if (n > 5)
            {
                var next = new Dictionary<ulong, int>();
                var input = new byte[n];
                int done = 0;
                foreach (ulong parent in old.Keys)
                {
                    var d = Decode(parent, n - 1);
                    int cursor = 0;
                    for (int z = 0; z < size; z++)
                    {
                        if (cursor < d.Length && d[cursor] == z)
                        {
                            cursor++;
                            continue;
                        }

                        Array.Copy(d, 0, input, 0, cursor);
                        input[cursor] = (byte)z;
                        Array.Copy(d, cursor, input, cursor + 1, d.Length - cursor);
                        ulong key = Canonical(input, out int stabilizer);
                        if (next.TryGetValue(key, out int previous))
                        {
                            if (previous != stabilizer)
                                throw new Exception("Inconsistent stabilizer");
                        }
                        else
                            next.Add(key, stabilizer);
                    }

                    if (++done % 20000 == 0)
                        Console.WriteLine($"q={q}, k={n}, processed {done}/{old.Count}");
                }

                old = next;
            }

            // Distinct keys give distinct orbits. Their lengths must recover every labelled set.
            long mass = 0;
            foreach (int s in old.Values)
            {
                if (group % s != 0)
                    throw new Exception("Nonintegral orbit length");
                mass += group / s;
            }

            if (mass != Binomial(size, n))
                throw new Exception($"Incomplete orbit mass {mass} for {n}");
            var filename = prefix + "-" + n + ".bin";
            using (var writer = new BinaryWriter(File.Create(filename + ".tmp")))
            {
                writer.Write(q);
                writer.Write(n);
                writer.Write(old.Count);
                foreach (var item in old.OrderBy(k => k.Key))
                {
                    writer.Write(Decode(item.Key, n));
                    writer.Write((ushort)item.Value);
                }
            }

            File.Move(filename + ".tmp", filename, true);
            Console.WriteLine($"q={q}, k={n}, {old.Count} orbits, {mass} labeled sets");
        }
    }

    public static void Build(int modulus, int maximum, string prefix)
    {
        if (maximum < 5 || maximum > 9)
            throw new ArgumentOutOfRangeException(nameof(maximum));
        new NinePencilOrbits(modulus).Run(prefix, maximum);
    }
}
