using System;
using System.Collections.Generic;
using System.IO;
using System.Text.Json;

// Exact translated-slope test for normalized nonzero coefficients in GF(128).
public sealed class SparseGraphs
{
    private readonly int[] exp = new int[254];
    private readonly int[] log = new int[128];
    private readonly int[] first = new int[128];
    private readonly int[] seen = new int[128];

    public SparseGraphs()
    {
        int x = 1;
        for (int i = 0; i < 127; i++)
        {
            exp[i] = exp[i + 127] = x;
            log[x] = i;
            x <<= 1;
            if (x >= 128) x ^= 193;
        }
        if (x != 1) throw new InvalidDataException("Field generator mismatch");
    }

    private int Divide(int a, int b) => a == 0 ? 0 : exp[log[a] + 127 - log[b]];

    private bool Origin(int[] values, int type)
    {
        Array.Clear(first, 0, first.Length);
        int repeated = -1;
        for (int x = 1; x < 128; x++)
        {
            int slope = Divide(values[x], x);
            int count = ++first[slope];
            if (count <= 1) continue;
            if ((repeated >= 0 && repeated != slope) || count >= type) return false;
            repeated = slope;
        }
        return repeated >= 0 && first[repeated] == type - 1;
    }

    private bool Translates(int[] values)
    {
        for (int a = 1; a < 128; a++)
        {
            Array.Clear(seen, 0, seen.Length);
            for (int t = 1; t < 128; t++)
            {
                int slope = Divide(values[a] ^ values[a ^ t], t);
                if (++seen[slope] > first[slope]) return false;
            }
        }
        return true;
    }

    public sealed class Family
    {
        public int[] exponents { get; set; }
        public int[][] parameters { get; set; }
        public int[] offsets { get; set; }
    }

    public static void Run(string input, string output, int type = 4)
    {
        var f = new SparseGraphs();
        var rows = new List<object>();
        foreach (Family family in JsonSerializer.Deserialize<Family[]>(File.ReadAllText(input)))
        {
            int[] degrees = family.exponents;
            int[][] basis = family.parameters;
            int dimension = basis[0].Length;
            if (dimension > 3) throw new InvalidDataException("Unreduced coefficient family");
            int count = 1;
            for (int j = 0; j < dimension; j++) count = checked(count * 127);
            var powers = new int[degrees.Length][];
            for (int i = 0; i < degrees.Length; i++)
            {
                powers[i] = new int[128];
                for (int x = 1; x < 128; x++) powers[i][x] = f.log[x] * degrees[i] % 127;
            }
            int origins = 0;
            int[] values = new int[128], parameters = new int[dimension];
            var matches = new List<int[]>();
            for (int index = 0; index < count; index++)
            {
                int number = index;
                for (int j = 0; j < dimension; j++) { parameters[j] = number % 127; number /= 127; }
                Array.Clear(values, 0, values.Length);
                for (int i = 0; i < degrees.Length; i++)
                {
                    int coefficient = family.offsets == null ? 0 : family.offsets[i];
                    for (int j = 0; j < dimension; j++) coefficient += parameters[j] * basis[i][j];
                    coefficient %= 127;
                    for (int x = 1; x < 128; x++) values[x] ^= f.exp[coefficient + powers[i][x]];
                }
                if (!f.Origin(values, type)) continue;
                origins++;
                if (f.Translates(values)) matches.Add((int[])parameters.Clone());
            }
            rows.Add(new { degrees, dimension, count, origins, matches });
        }
        File.WriteAllText(output, JsonSerializer.Serialize(rows));
    }
}
