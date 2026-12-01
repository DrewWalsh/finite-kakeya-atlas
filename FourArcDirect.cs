using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

/// <summary>Enumerate every anchored support through order 64, independently of the half-space solver.</summary>
public sealed class FourArcDirect
{
    readonly int q, degree, size;
    readonly int[,] product, power;
    readonly int[] inverse, square, trace, root, position, domain, chosen, weights;
    readonly HashSet<ulong> visited = new();
    readonly List<object> hits = new();
    long orbits, localPasses, tracePasses;

    FourArcDirect(int order, int modulus)
    {
        q = order;
        degree = BitOperations.Log2((uint)q);
        size = q / 8;
        product = new int[q, q];
        power = new int[q, q];
        inverse = new int[q];
        square = new int[q];
        trace = new int[q];
        root = new int[q];
        position = new int[q];
        chosen = new int[size];
        weights = new int[size];

        for (int a = 0; a < q; a++)
        for (int b = 0; b < q; b++)
        {
            int x = a, y = b, value = 0;
            while (y > 0)
            {
                if ((y & 1) != 0) value ^= x;
                y >>= 1;
                x <<= 1;
                if ((x & q) != 0) x ^= modulus;
            }
            product[a,b] = value;
        }
        for (int a = 0; a < q; a++)
        {
            power[a,0] = 1;
            for (int j = 1; j < q; j++) power[a,j] = product[a,power[a,j-1]];
            inverse[a] = power[a,q-2];
            square[a] = product[a,a];
            for (int j = 0; j < degree; j++) trace[a] ^= power[a,1 << j];
            if ((a & 1) == 0) root[square[a] ^ a] = a;
        }
        domain = Enumerable.Range(0,q).Where(a => trace[a] == 0).ToArray();
        for (int i = 0; i < domain.Length; i++) position[domain[i]] = i;
    }

    void MarkOrbit()
    {
        var image = (int[]) chosen.Clone();
        for (int j = 0; j < degree; j++)
        {
            foreach (int translate in image)
            {
                ulong mask = 0;
                foreach (int x in image) mask |= 1UL << position[x ^ translate];
                visited.Add(mask);
            }
            for (int i = 0; i < size; i++) image[i] = square[image[i]];
        }
    }

    int PlaneMoment(int beta, int exponent)
    {
        int t = root[beta];
        return 1 ^ power[t,exponent] ^ power[t ^ 1,exponent];
    }

    bool GlobalMoments(int lambda, int[] beta)
    {
        for (int gap = 1; gap <= degree / 2; gap++)
        {
            int exponent = 1 + (1 << gap), cap = q - 1 - exponent;
            int infinity = PlaneMoment(lambda, exponent);
            int[] symbols = beta.Select(b => PlaneMoment(b, exponent)).ToArray();
            for (int k = 0; k <= cap; k++)
            {
                if ((k & exponent) != 0) continue;
                int sum = k == cap ? infinity : 0;
                for (int i = 0; i < size; i++)
                {
                    int a = root[chosen[i]];
                    sum ^= product[power[a,k] ^ power[a ^ 1,k],symbols[i]];
                }
                if (sum != 0) return false;
            }
        }
        return true;
    }

    void Check(ulong mask)
    {
        if (visited.Contains(mask)) return;
        MarkOrbit();
        orbits++;
        for (int i = 0; i < size; i++)
        {
            int denominator = 1;
            for (int j = 0; j < size; j++)
                if (j != i) denominator = product[denominator,chosen[i] ^ chosen[j]];
            weights[i] = inverse[denominator];
        }

        int forcedScale = -1;
        for (int i = 0; i < size; i++)
        {
            int constant = 0, multiplier = 1 ^ square[weights[i]];
            for (int j = 0; j < size; j++)
            {
                if (i == j) continue;
                int v = inverse[chosen[i] ^ chosen[j]];
                constant ^= v;
                multiplier ^= product[v,square[weights[j]]];
            }
            if (multiplier == 0)
            {
                if (constant != 0) return;
                continue;
            }
            int scale = product[constant,inverse[multiplier]];
            if (forcedScale >= 0 && forcedScale != scale) return;
            forcedScale = scale;
        }

        for (int scale = 1; scale < q; scale++)
        {
            if ((forcedScale >= 0 && forcedScale != scale) || trace[scale] != 0) continue;
            localPasses++;
            int lambda = square[scale];
            int[] beta = weights.Select(w => product[lambda,square[square[w]]]).ToArray();
            if (beta.Any(b => trace[b] != 0)) continue;
            tracePasses++;
            if (GlobalMoments(lambda, beta))
                hits.Add(new { B = (int[]) chosen.Clone(), lambda, beta });
        }
    }

    void Choose(int first, int depth, ulong mask)
    {
        if (depth == size)
        {
            Check(mask);
            return;
        }
        for (int i = first; i <= domain.Length - (size - depth); i++)
        {
            chosen[depth] = domain[i];
            Choose(i + 1, depth + 1, mask | 1UL << i);
        }
    }

    public static void Run(int q, int poly, string output)
    {
        if (q != 16 && q != 32 && q != 64)
            throw new ArgumentOutOfRangeException(nameof(q), "Choose order 16, 32, or 64.");
        var search = new FourArcDirect(q, poly);
        search.Choose(1, 1, 1);
        var record = new {
            q, poly, search.orbits, anchoredSets = search.visited.Count,
            passes = new long[] { search.localPasses, search.tracePasses, search.hits.Count },
            cases = search.hits
        };
        File.WriteAllText(output, JsonSerializer.Serialize(record));
        Console.WriteLine("Order {0}, {1} support orbits, {2} passing support and scale pairs",
                          q, search.orbits, search.hits.Count);
    }
}
