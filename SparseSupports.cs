using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

// Complete support search. A uniquely occupied forbidden coefficient needs a second term.
public sealed class SparseSupports
{
    private const int Rows = 384;
    private readonly int[] degrees;
    private readonly int cap;
    private readonly int[][][] contributions;
    private readonly List<ulong>[] terms = new List<ulong>[Rows];
    private readonly int[] counts = new int[Rows];
    private readonly ulong[] singletons = new ulong[6];
    private readonly ulong[] incompatible = new ulong[63];
    private readonly List<int[]> kept = new List<int[]>();
    private long nodes;

    private static int First(ulong mask) => BitOperations.TrailingZeroCount(mask);
    private static ulong Bit(int i) => 1UL << i;

    public SparseSupports(int[] supportDegrees, int maximumTerms)
    {
        degrees = supportDegrees;
        cap = maximumTerms;
        for (int r = 0; r < Rows; r++) terms[r] = new List<ulong>();
        contributions = new int[degrees.Length][][];
        for (int i = 0; i < degrees.Length; i++) contributions[i] = new int[degrees.Length][];
        for (int i = 0; i < degrees.Length; i++)
        for (int k = i; k < degrees.Length; k++)
        {
            var rows = new List<int>();
            for (int s = 1; s <= 3; s++)
            {
                int j = 1 + (1 << s);
                for (int swap = 0; swap < (i == k ? 1 : 2); swap++)
                {
                    int a = degrees[swap == 0 ? i : k], b = degrees[swap == 0 ? k : i];
                    int e = 1 + (a + (b << s) - 1) % 127;
                    if (e == j || (e & j) != j) continue;
                    int row = (s - 1) * 128 + e;
                    rows.Add(row);
                    terms[row].Add(Bit(i) | Bit(k));
                }
            }
            contributions[i][k] = contributions[k][i] = rows.ToArray();
        }
    }

    private void Change(int i, ulong earlier, int step)
    {
        earlier |= Bit(i);
        while (earlier != 0)
        {
            int k = First(earlier);
            earlier &= earlier - 1;
            foreach (int row in contributions[i][k])
            {
                int old = counts[row];
                counts[row] += step;
                if (old == 1 || counts[row] == 1) singletons[row/64] ^= Bit(row%64);
            }
        }
    }

    private void Include(ulong chosen, ulong free, int size, ulong addition)
    {
        ulong expanded = chosen, available = free & ~addition;
        for (ulong bits = addition; bits != 0; bits &= bits - 1)
        {
            int i = First(bits);
            Change(i, expanded, 1);
            expanded |= Bit(i);
            available &= ~incompatible[i];
        }
        Visit(expanded, available, size + BitOperations.PopCount(addition));
        // Removing in the same order is safe when the current set is used each time.
        for (ulong bits = addition; bits != 0; bits &= bits - 1)
        {
            int i = First(bits);
            expanded &= ~Bit(i);
            Change(i, expanded, -1);
        }
    }

    private bool Feasible(ulong pair, ulong chosen, ulong free, int room)
    {
        ulong add = pair & ~chosen;
        if (add == 0 || (add & ~free) != 0) return false;
        if ((add & (add - 1)) == 0) return true;
        return room >= 2 && (incompatible[First(add)] & add) == 0;
    }

    private void Visit(ulong chosen, ulong free, int size)
    {
        nodes++;
        int room = cap - size, best = -1, width = int.MaxValue;
        for (int word = 0; word < singletons.Length; word++)
        for (ulong bits = singletons[word]; bits != 0; bits &= bits - 1)
        {
            if (room == 0) return;
            int row = 64 * word + First(bits), n = 0;
            foreach (ulong pair in terms[row])
                if (Feasible(pair, chosen, free, room) && ++n >= width) break;
            if (n == 0) return;
            if (n < width) { width = n; best = row; }
        }
        if (best < 0)
        {
            if (chosen != 0)
                kept.Add(Enumerable.Range(0, degrees.Length).Where(i => (chosen & Bit(i)) != 0)
                                   .Select(i => degrees[i]).ToArray());
            if (room == 0) return;
            while (free != 0)
            {
                ulong next = free & (0UL - free);
                free ^= next;
                Include(chosen, free, size, next);
            }
            return;
        }
        // Partition completions by their first additional term in this equation.
        Span<ulong> forbidden = stackalloc ulong[64];
        int total = 0;
        foreach (ulong pair in terms[best])
        {
            if (!Feasible(pair, chosen, free, room)) continue;
            ulong add = pair & ~chosen;
            Include(chosen, free, size, add);
            if ((add & (add - 1)) == 0) free &= ~add;
            else
            {
                int i = First(add), k = First(add & (add - 1));
                incompatible[i] |= Bit(k);
                incompatible[k] |= Bit(i);
                forbidden[total++] = add;
            }
        }
        for (int j = 0; j < total; j++)
        {
            ulong add = forbidden[j];
            int i = First(add), k = First(add & (add - 1));
            incompatible[i] &= ~Bit(k);
            incompatible[k] &= ~Bit(i);
        }
    }

    public static void Run(int maxDegree, int maxTerms, string path)
    {
        if (maxDegree < 2 || maxDegree > 126 || maxDegree % 2 != 0 || maxTerms < 1)
            throw new ArgumentOutOfRangeException();
        int[] degrees = Enumerable.Range(1, maxDegree/2).Select(i => 2*i).ToArray();
        var scan = new SparseSupports(degrees, Math.Min(degrees.Length, maxTerms));
        scan.Visit(0, (1UL << degrees.Length)-1, 0);
        File.WriteAllText(path, JsonSerializer.Serialize(new {maxDegree, maxTerms, scan.nodes, scan.kept}));
        Console.WriteLine(scan.kept.Count + " supports in " + scan.nodes + " branches");
    }
}
