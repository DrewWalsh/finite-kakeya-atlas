// Enumerate normalized choices of one line in every direction of a finite affine plane.
// Run with a current PowerShell: Add-Type -Path ./KakeyaSpectrum.cs
// [KakeyaSpectrum]::Count(11) returns JSON including a witness for every size.
using System;
using System.Collections.Generic;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text.Json;

public sealed class KakeyaSpectrum
{
    private readonly int q;
    private readonly ulong[] first, second, third;
    private readonly long[] frequencies;
    private readonly int[][] examples;
    private readonly int[] intercepts;
    private readonly int selectedSize;
    private readonly List<int[]> selected = new List<int[]>();

    private KakeyaSpectrum(int order, int target = -1)
    {
        if (Array.IndexOf(new[] { 2, 3, 4, 5, 7, 8, 9, 11, 13 }, order) < 0)
            throw new ArgumentException("Choose a supported prime power from 2 to 13.");
        q = order;
        selectedSize = target;
        int lines = (q + 1) * q;
        first = new ulong[lines]; second = new ulong[lines]; third = new ulong[lines];
        frequencies = new long[q * q + 1];
        examples = new int[q * q + 1][];
        intercepts = new int[q + 1];
        for (int d = 0; d <= q; ++d)
            for (int b = 0; b < q; ++b)
                for (int k = 0; k < q; ++k)
                {
                    int x = d == 0 ? b : k;
                    int y = d == 0 ? k : LineHeight(d - 1, k, b);
                    int point = q * x + y;
                    ulong[] bank = point < 64 ? first : point < 128 ? second : third;
                    bank[d * q + b] |= 1UL << (point % 64);
                }
    }

    private int LineHeight(int m, int x, int b)
    {
        if (q == 4 || q == 8)
        {
            int product = 0, polynomial = q == 4 ? 7 : 13;
            while (x != 0)
            {
                if ((x & 1) != 0) product ^= m;
                x >>= 1;
                m <<= 1;
                if ((m & q) != 0) m ^= polynomial;
            }
            return product ^ b;
        }
        if (q == 9)
        {
            // Elements have the form a + bt, with t^2 = -1 over F3.
            int real = (m % 3) * (x % 3) + 2 * (m / 3) * (x / 3) + b % 3;
            int imaginary = (m % 3) * (x / 3) + (m / 3) * (x % 3) + b / 3;
            return real % 3 + 3 * (imaginary % 3);
        }
        return (m * x + b) % q;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private void Record(int size, int last)
    {
        if (size == selectedSize)
        {
            intercepts[q] = last;
            selected.Add((int[])intercepts.Clone());
        }
        if (frequencies[size]++ == 0)
        {
            intercepts[q] = last;
            examples[size] = (int[])intercepts.Clone();
        }
    }

    private void Visit(int d, ulong a, ulong b, ulong c, bool scaled)
    {
        // Until the first nonzero intercept, all its nonzero values are related
        // by the common scalar (x,y) -> (sx,sy).
        int limit = scaled ? q : 2;
        int offset = d * q;
        if (d == q)
        {
            if (q * q <= 128)
                for (int j = 0; j < limit; ++j)
                    Record(BitOperations.PopCount(a | first[offset + j])
                         + BitOperations.PopCount(b | second[offset + j]), j);
            else
                for (int j = 0; j < limit; ++j)
                    Record(BitOperations.PopCount(a | first[offset + j])
                         + BitOperations.PopCount(b | second[offset + j])
                         + BitOperations.PopCount(c | third[offset + j]), j);
            return;
        }
        for (int j = 0; j < limit; ++j)
        {
            intercepts[d] = j;
            Visit(d + 1, a | first[offset + j], b | second[offset + j],
                  c | third[offset + j], scaled || j != 0);
        }
    }

    private void Run()
    {
        Visit(2, first[0] | first[q], second[0] | second[q],
              third[0] | third[q], false);
    }

    public static string Collect(int order, int size)
    {
        var scan = new KakeyaSpectrum(order, size);
        scan.Run();
        return JsonSerializer.Serialize(scan.selected);
    }

    public static string Count(int order)
    {
        var scan = new KakeyaSpectrum(order);
        scan.Run();
        var results = new List<object>();
        for (int k = 0; k < scan.frequencies.Length; ++k)
        {
            long count = scan.frequencies[k];
            if (count == 0) continue;
            // All lines through one point give one normalized tuple. Every
            // other normalized tuple has q-1 scalar and q^2 translated copies.
            long weight = (long)order * order * (k == order*order ? 1 : order-1);
            results.Add(new { size=k, presentations=count*weight, intercepts=scan.examples[k] });
        }
        return JsonSerializer.Serialize(new { order, results });
    }
}
