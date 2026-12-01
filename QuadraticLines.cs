using System;
using System.Collections.Generic;
using System.Numerics;
using System.Text.Json;

public static class QuadraticLines
{
    public sealed class Case
    {
        public int mask { get; set; }
        public int[] logs { get; set; }
        public int[] @base { get; set; }
        public int[][] gen { get; set; }
        public int[][] offsets { get; set; }
    }

    private static object Check(Case candidate)
    {
        var slopes = (int[])candidate.@base.Clone();
        var seen = new int[128];
        var counts = new int[128];
        var other = new int[128];
        var matches = new List<object>();
        var originTypes = new SortedDictionary<int, int>();
        int limit = 1 << candidate.gen.Length;
        for (int n = 0; n < limit; n++)
        {
            if (n > 0)
            {
                int index = BitOperations.TrailingZeroCount((uint)n);
                var change = candidate.gen[index];
                for (int t = 1; t < 128; t++)
                    slopes[t] ^= change[t];
            }

            // At most one slope through the origin can occur more than once.
            int repeated = -1;
            bool valid = true;
            for (int t = 1; t < 128; t++)
            {
                int slope = slopes[t];
                if (seen[slope] != n + 1)
                {
                    seen[slope] = n + 1;
                    counts[slope] = 1;
                }
                else if (repeated < 0 || repeated == slope)
                {
                    repeated = slope;
                    counts[slope]++;
                }
                else
                {
                    valid = false;
                    break;
                }
            }
            if (!valid) continue;
            int type = repeated < 0 ? 2 : 1 + counts[repeated];
            if ((type & (type - 1)) != 0) continue;
            originTypes.TryGetValue(type, out int origins);
            originTypes[type] = origins + 1;

            // All affine points must see precisely the same multiset of slopes.
            foreach (var offset in candidate.offsets)
            {
                Array.Clear(other, 0, other.Length);
                for (int t = 1; t < 128; t++)
                {
                    int slope = slopes[t] ^ offset[t];
                    if (seen[slope] != n + 1 || ++other[slope] > counts[slope])
                    {
                        valid = false;
                        break;
                    }
                }
                if (!valid) break;
            }
            if (valid)
                matches.Add(new { type, word = n ^ (n >> 1) });
        }
        return new { candidate.mask, candidate.logs, dimension = candidate.gen.Length,
                     originTypes, records = matches };
    }

    public static string Run(string input)
    {
        var results = new List<object>();
        foreach (var candidate in JsonSerializer.Deserialize<Case[]>(input))
            results.Add(Check(candidate));
        return JsonSerializer.Serialize(results);
    }
}
