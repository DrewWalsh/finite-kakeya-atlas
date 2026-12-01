using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

/// <summary>Count all binary linear maps by the number of missing projective directions, through degree six.</summary>
public sealed class BinarySlopeCensus
{
    readonly int q, h, modulus;
    readonly ulong[,] slopeBits;
    readonly int[] values, images;
    readonly SortedDictionary<int,long> counts = new();
    readonly SortedDictionary<int,int[]> examples = new();

    BinarySlopeCensus(int q, int modulus)
    {
        this.q = q;
        this.modulus = modulus;
        h = BitOperations.Log2((uint) q);
        slopeBits = new ulong[q,q];
        values = new int[q];
        images = new int[h];
        for (int x = 1; x < q; x++)
        for (int slope = 0; slope < q; slope++)
        {
            int y = 0, a = x, b = slope;
            while (b > 0)
            {
                if ((b & 1) != 0) y ^= a;
                b >>= 1;
                a <<= 1;
                if ((a & q) != 0) a ^= modulus;
            }
            slopeBits[x,y] = 1UL << slope;
        }
    }

    void Record(ulong used, long multiplicity)
    {
        int missing = q + 1 - BitOperations.PopCount(used);
        counts.TryGetValue(missing, out long current);
        counts[missing] = current + multiplicity;
        if (!examples.ContainsKey(missing)) examples[missing] = (int[]) images.Clone();
    }

    void Choose(int bit, ulong used, bool normalized)
    {
        if (bit == h)
        {
            Record(used, normalized ? q*(q-1) : q);
            return;
        }
        int size = 1 << bit;
        for (int y = 0; y < (normalized ? q : 2); y++)
        {
            images[bit] = y;
            ulong extended = used;
            for (int x = 0; x < size; x++)
            {
                int v = values[x] ^ y;
                values[x+size] = v;
                extended |= slopeBits[x+size,v];
            }
            Choose(bit+1, extended, normalized || y != 0);
        }
    }

    public static void Run(int q, int modulus, string output)
    {
        if (q != 4 && q != 8 && q != 16 && q != 32 && q != 64)
            throw new ArgumentOutOfRangeException(nameof(q));
        var search = new BinarySlopeCensus(q, modulus);
        // Subtract f(1)*x, then normalize the first nonzero remaining binary basis image to 1.
        search.Choose(1, 1, false);
        long maps = search.counts.Values.Sum();
        if (maps != 1L << (search.h * search.h)) throw new InvalidDataException("Orbit count");
        var record = new {q, modulus, maps, search.counts, search.examples};
        File.WriteAllText(output,JsonSerializer.Serialize(record));
        Console.WriteLine("Order {0}, {1} maps, missing counts {2}", q,maps,string.Join(",",search.counts.Keys));
    }
}
