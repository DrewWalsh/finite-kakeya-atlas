using System;
using System.Numerics;
using System.Collections.Generic;
using System.Text.Json;

public static class MathonNuclei
{
    public sealed class Data
    {
        public int[][] points { get; set; }
        public int dimension { get; set; }
        public ulong[][] columns { get; set; }
        public int[][] multiply { get; set; }
        public int[] inverse { get; set; }
    }

    // Field addition is XOR. The rows below are binary equations on the even-code coordinates.
    static int Top(UInt128 x)
    {
        ulong h = (ulong)(x >> 64);
        return h > 0 ? 64 + BitOperations.Log2(h) : BitOperations.Log2((ulong)x);
    }

    static int Parity(UInt128 x) => (BitOperations.PopCount((ulong)x) + BitOperations.PopCount((ulong)(x >> 64))) & 1;
    private static string Run(string input, int[][] product, int[] inverses)
    {
        var d = JsonSerializer.Deserialize<Data>(input);
        int w = d.dimension;
        if (w > 128 || w < 1)
            throw new Exception("Column dimension");
        d.multiply = product;
        d.inverse = inverses;
        var col = new UInt128[d.points.Length];
        for (int i = 0; i < col.Length; i++)
            col[i] = d.columns[i][0] | ((UInt128)d.columns[i][1] << 64);
        var hist = new int[w + 1];
        var large = new List<object>();
        var hits = new List<object>();
        var rows = new UInt128[129 * 7 + 1];
        var pivots = new UInt128[w];
        for (int N = 0; N < 128 * 128 + 129; N++)
        {
            int nx = N / 128, ny = N % 128, inf = N - 16384; // The elation (x,y) -> (x,y+x) pairs the nonfixed nuclei.
            int partner = inf < 0 ? nx * 128 + (ny ^ nx) : inf == 128 ? N : 16384 + (inf ^ 1);
            if (partner < N)
                continue;
            int multiplicity = partner == N ? 1 : 2;
            Array.Clear(rows, 0, rows.Length);
            Array.Clear(pivots, 0, w);
            for (int i = 0; i < col.Length; i++)
            {
                int x = d.points[i][0], y = d.points[i][1], a, z;
                if (inf >= 0)
                {
                    if (inf == 128)
                    {
                        a = x;
                        z = y;
                    }
                    else
                    {
                        a = y ^ d.multiply[inf][x];
                        z = x;
                    }
                }
                else if (nx == x && ny == y)
                {
                    rows[903] = col[i];
                    continue;
                }
                else if (nx == x)
                {
                    a = 128;
                    z = d.inverse[ny ^ y];
                }
                else
                {
                    z = d.inverse[nx ^ x];
                    a = d.multiply[ny ^ y][z];
                }

                while (z > 0)
                {
                    int b = BitOperations.TrailingZeroCount((uint)z);
                    rows[7 * a + b] ^= col[i];
                    z &= z - 1;
                }
            }

            // Add the seven bits of the coordinate sum on each ray, and exclude the nucleus itself.
            int rank = 0;
            foreach (var row in rows)
            {
                UInt128 r = row;
                while (r != 0)
                {
                    int j = Top(r);
                    if (pivots[j] == 0)
                    {
                        pivots[j] = r;
                        rank++;
                        break;
                    }

                    r ^= pivots[j];
                }

                if (rank == w)
                    break;
            }

            int dim = w - rank;
            hist[dim] += multiplicity;
            if (dim == 0)
                continue;
            if (dim > 20)
            {
                large.Add(new { N, dim });
                continue;
            }

            // The remaining coefficient space is small, so expand every nonzero word.
            var basis = new List<UInt128>();
            for (int j = 0; j < w; j++)
                if (pivots[j] == 0)
                {
                    UInt128 v = (UInt128)1 << j;
                    for (int k = 0; k < w; k++)
                        if (Parity(v & pivots[k]) != 0)
                            v ^= (UInt128)1 << k;
                    basis.Add(v);
                }

            UInt128 word = 0;
            for (int s = 1; s < (1 << dim); s++)
            {
                word ^= basis[BitOperations.TrailingZeroCount((uint)s)];
                int n = 0;
                foreach (var c in col)
                    n += Parity(c & word);
                if (n == 132)
                {
                    var points = new List<int[]>();
                    for (int i = 0; i < col.Length; i++)
                        if (Parity(col[i] & word) > 0)
                            points.Add(d.points[i]);
                    hits.Add(new { N, points });
                }
            }
        }

        int total = 0;
        foreach (int num in hist)
            total += num;
        if (total != 16513)
            throw new Exception("Nucleus orbits incomplete");
        return JsonSerializer.Serialize(new { dimensions = hist, large, hits });
    }

    public static void ScanDirectory(string folder, string fieldFile, int first, int stop)
    {
        var field = JsonSerializer.Deserialize<Data>(System.IO.File.ReadAllText(fieldFile));
        for (int i = first; i < stop; i++)
        {
            string path = System.IO.Path.Combine(folder, "nuclei-" + i + ".json");
            if (System.IO.File.Exists(path))
                continue;
            var source = System.IO.File.ReadAllText(System.IO.Path.Combine(folder, i + ".json"));
            var result = Run(source, field.multiply, field.inverse);
            System.IO.File.WriteAllText(path + ".tmp", result);
            System.IO.File.Move(path + ".tmp", path, true);
            Console.WriteLine("Nuclei complete for Mathon class " + i);
        }
    }
}
