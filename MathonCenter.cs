using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Runtime.Intrinsics.X86;
using System.Text.Json;

public static class MathonCenter
{
    public sealed class Input
    {
        public ulong[][] words { get; set; }
        public ulong[][] rays { get; set; }
    }

    // Every 8-subset of a 28- or 29-ray block must be contained in at least one allowed set.
    // Its complement is a set of 17 rays that can all be erased together.
    private sealed class Cover
    {
        private readonly int[, ] choose = new int[31, 9];
        private readonly int[] lower = new int[1 << 14];
        private readonly int[, ] upper = new int[9, 1 << 15];
        public Cover()
        {
            for (int n = 0; n < 31; n++)
            {
                choose[n, 0] = 1;
                for (int j = 1; n > 0 && j <= Math.Min(8, n); j++)
                    choose[n, j] = choose[n - 1, j] + choose[n - 1, j - 1];
            }

            for (int mask = 0; mask < lower.Length; mask++)
                lower[mask] = RankPart(mask, 0, 0);
            for (int count = 0; count <= 8; count++)
                for (int mask = 0; mask < 1 << 15; mask++)
                    upper[count, mask] = RankPart(mask, 14, count);
        }

        private int RankPart(int mask, int shift, int count)
        {
            int value = 0;
            for (int j = 0; mask != 0 && count < 8; j++, mask >>= 1)
                if ((mask & 1) != 0)
                    value += choose[j + shift, ++count];
            return value;
        }

        private int Rank(uint mask)
        {
            int lo = (int)(mask & 16383);
            return lower[lo] + upper[BitOperations.PopCount((uint)lo), mask >> 14];
        }

        private static uint Deposit(uint bits, uint positions)
        {
            if (Bmi2.IsSupported)
                return Bmi2.ParallelBitDeposit(bits, positions);
            uint result = 0;
            for (; positions != 0; positions &= positions - 1, bits >>= 1)
                if ((bits & 1) != 0)
                    result |= positions & (0u - positions);
            return result;
        }

        public uint[] Generate(int n)
        {
            int extra = n - 17;
            var marked = new bool[choose[n, 8]];
            uint limit = 1u << n;
            var small = Enumerable.Range(0, 1 << extra).Select(x => (uint)x).Where(x => BitOperations.PopCount(x) == 8).ToArray();
            var seeds = new List<uint>();
            uint state = 5541, set = 255;
            while (set < limit)
            {
                if (!marked[Rank(set)])
                {
                    uint allowed = set;
                    while (BitOperations.PopCount(allowed) < extra)
                    {
                        state ^= state << 13;
                        state ^= state >> 17;
                        state ^= state << 5;
                        allowed |= 1u << (int)(state % (uint)n);
                    }

                    seeds.Add((limit - 1) ^ allowed);
                    foreach (uint subset in small)
                        marked[Rank(Deposit(subset, allowed))] = true;
                }

                uint bit = set & (0u - set), next = set + bit;
                set = next | (((next ^ set) >> 2) / bit);
            }

            if (Array.IndexOf(marked, false) >= 0)
                throw new Exception("Incomplete erasure cover");
            seeds.Sort();
            return seeds.ToArray();
        }
    }

    private sealed class Scan
    {
        private readonly Input data;
        private readonly ulong[][] levels = new ulong[18][];
        private readonly ulong[][] table;
        private readonly int limbs;
        private long spaces, vectors;
        private readonly HashSet<ulong> hits = new HashSet<ulong>();
        private uint[] seeds;
        private int offset;
        public Scan(Input data)
        {
            this.data = data;
            if (data.words.Length != 53 || data.rays.Length != 113)
                throw new Exception("Unexpected code");
            limbs = data.words[0].Length;
            for (int j = 0; j < levels.Length; j++)
                levels[j] = new ulong[data.words.Length];
            for (int j = 0; j < data.words.Length; j++)
                levels[0][j] = 1ul << j;
            table = new ulong[7 * 256][];
            for (int chunk = 0; chunk < 7; chunk++)
            {
                table[chunk * 256] = new ulong[limbs];
                for (int s = 1; s < 256; s++)
                {
                    int bit = 8 * chunk + BitOperations.TrailingZeroCount((uint)s);
                    var prev = table[chunk * 256 + (s & (s - 1))];
                    var word = table[chunk * 256 + s] = new ulong[limbs];
                    if (bit < data.words.Length)
                        for (int j = 0; j < limbs; j++)
                            word[j] = prev[j] ^ data.words[bit][j];
                }
            }
        }

        private bool Target(ulong parameters)
        {
            var a = table[(byte)parameters];
            var b = table[256 + (byte)(parameters >> 8)];
            var c = table[512 + (byte)(parameters >> 16)];
            var d = table[768 + (byte)(parameters >> 24)];
            var e = table[1024 + (byte)(parameters >> 32)];
            var f = table[1280 + (byte)(parameters >> 40)];
            var g = table[1536 + (byte)(parameters >> 48)];
            int weight = 0;
            for (int j = 0; j < limbs; j++)
            {
                weight += BitOperations.PopCount(a[j] ^ b[j] ^ c[j] ^ d[j] ^ e[j] ^ f[j] ^ g[j]);
                if (weight > 132)
                    return false;
            }

            return weight == 132;
        }

        private void Enumerate(int depth, int dim)
        {
            spaces++;
            vectors += (1L << dim) - 1;
            ulong word = 0;
            for (int i = 1; i < (1 << dim); i++)
            {
                word ^= levels[depth][BitOperations.TrailingZeroCount((uint)i)];
                if (Target(word))
                    hits.Add(word);
            }
        }

        private int Shorten(int depth, int dim, int ray)
        {
            var equations = data.rays[ray];
            var current = levels[depth];
            var next = levels[depth + 1];
            Span<int> labels = stackalloc int[4];
            labels.Clear();
            Span<ulong> back = stackalloc ulong[4];
            int free = 0;
            for (int i = 0; i < dim; i++)
            {
                ulong v = current[i];
                int label = 0;
                for (int j = 0; j < equations.Length; j++)
                    label |= (BitOperations.PopCount(v & equations[j]) & 1) << j;
                while (label != 0)
                {
                    int j = BitOperations.TrailingZeroCount((uint)label);
                    if (labels[j] == 0)
                    {
                        labels[j] = label;
                        back[j] = v;
                        break;
                    }

                    label ^= labels[j];
                    v ^= back[j];
                }

                if (label == 0)
                    next[free++] = v;
            }

            return free;
        }

        // Traverse the sorted erasure masks as a binary trie and reuse common shortenings.
        private void Visit(int bit, int lo, int hi, int depth, int dim)
        {
            if (lo == hi || dim == 0)
                return;
            if (depth == 17 || dim <= 4)
            {
                Enumerate(depth, dim);
                return;
            }

            if (bit < 0)
                throw new Exception("Malformed erasure mask");
            int split = lo, end = hi;
            uint flag = 1u << bit;
            while (split < end)
            {
                int middle = (split + end) / 2;
                if ((seeds[middle] & flag) == 0)
                    split = middle + 1;
                else
                    end = middle;
            }

            if (lo < split)
                Visit(bit - 1, lo, split, depth, dim);
            if (split < hi)
            {
                int nextDim = Shorten(depth, dim, offset + bit);
                Visit(bit - 1, split, hi, depth + 1, nextDim);
            }
        }

        public string Run(uint[] small, uint[] large)
        {
            offset = 0;
            for (int g = 0; g < 4; g++)
            {
                int length = g == 0 ? 29 : 28;
                seeds = g == 0 ? large : small;
                Visit(length - 1, 0, seeds.Length, 0, 53);
                offset += length;
            }

            return JsonSerializer.Serialize(new { spaces, vectors, hits = hits.OrderBy(x => x) });
        }
    }

    public static void Run(string folder, int first, int stop)
    {
        var cover = new Cover();
        var small = cover.Generate(28);
        var large = cover.Generate(29);
        Console.WriteLine($"Certified 17-ray covers: {small.Length} and {large.Length} masks");
        for (int i = first; i < stop; i++)
        {
            string output = Path.Combine(folder, "center-result-" + i + ".json");
            if (File.Exists(output))
                continue;
            var data = JsonSerializer.Deserialize<Input>(File.ReadAllText(Path.Combine(folder, "central-" + i + ".json")));
            string json = new Scan(data).Run(small, large);
            File.WriteAllText(output + ".tmp", json);
            File.Move(output + ".tmp", output, true);
            Console.WriteLine($"Central nucleus {i}: {json}");
        }
    }
}
