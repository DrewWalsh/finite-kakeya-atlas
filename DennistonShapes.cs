using System;
using System.Linq;
using System.Collections.Generic;
using System.Numerics;
using System.Text.Json;

public static class DennistonShapes
{
    public sealed class Input
    {
        public int n { get; set; }
        public int dim { get; set; }
        public int[] indices { get; set; }
        public ulong[][] words { get; set; }
    }

    // Three bit-planes on 113 rays, stored in two groups of at most 64.
    private struct Word
    {
        public ulong a, b, c, d, e, f;
        public Word(ulong[] x)
        {
            a = x[0];
            b = x[1];
            c = x[2];
            d = x[3];
            e = x[4];
            f = x[5];
        }

        public static Word operator ^(Word v, Word w) => new Word
        {
            a = v.a ^ w.a,
            b = v.b ^ w.b,
            c = v.c ^ w.c,
            d = v.d ^ w.d,
            e = v.e ^ w.e,
            f = v.f ^ w.f
        };
        public int At(int pos)
        {
            ulong bit = 1ul << (pos % 64);
            if (pos < 64)
                return ((a & bit) != 0 ? 1 : 0) | ((b & bit) != 0 ? 2 : 0) | ((c & bit) != 0 ? 4 : 0);
            return ((d & bit) != 0 ? 1 : 0) | ((e & bit) != 0 ? 2 : 0) | ((f & bit) != 0 ? 4 : 0);
        }

        public ulong Low() => a | b | c;
        public ulong High() => d | e | f;
    }

    private sealed class Scan
    {
        private readonly Word[][] levels = new Word[21][];
        private readonly int[] available;
        private readonly int[] freeHistogram = new int[100];
        private long leaves, examined, lowWords;
        private readonly HashSet<(ulong, ulong)> masks = new HashSet<(ulong, ulong)>();
        public Scan(Input inp, int block)
        {
            available = inp.indices.Skip(block == 0 ? 0 : 1 + block * 28).Take(block == 0 ? 29 : 28).ToArray();
            for (int i = 0; i < 21; i++)
                levels[i] = new Word[inp.dim];
            for (int i = 0; i < inp.dim; i++)
                levels[0][i] = new Word(inp.words[i]);
        }

        // Retain exactly the span of the previous words that vanish at this ray.
        private int Shorten(int depth, int size, int pos)
        {
            Span<Word> pivots = stackalloc Word[6];
            Span<int> labels = stackalloc int[6];
            labels.Clear();
            var parent = levels[depth];
            var next = levels[depth + 1];
            int n = 0;
            for (int i = 0; i < size; i++)
            {
                Word v = parent[i];
                int sym = v.At(pos);
                while (sym != 0)
                {
                    int j = BitOperations.TrailingZeroCount((uint)sym);
                    if (labels[j] == 0)
                    {
                        labels[j] = sym;
                        pivots[j] = v;
                        break;
                    }

                    v ^= pivots[j];
                    sym ^= labels[j];
                }

                if (sym == 0)
                    next[n++] = v;
            }

            return n;
        }

        private void Leaves(int dim)
        {
            leaves++;
            freeHistogram[dim]++;
            Word v = default;
            var basis = levels[20];
            if (dim >= 31)
                throw new Exception("Unexpected shortening dimension");
            int end = 1 << dim;
            examined += end - 1;
            for (int seq = 1; seq < end; seq++)
            {
                v ^= basis[BitOperations.TrailingZeroCount((uint)seq)];
                ulong support = v.Low(), extra = v.High();
                int weight = BitOperations.PopCount(support) + BitOperations.PopCount(extra);
                if (weight > 33)
                    continue;
                if (weight < 33)
                    throw new Exception("Violation of the Vandermonde bound");
                masks.Add((support, extra));
                lowWords++;
            }
        }

        // One of the four blocks must contain at least 20 of the 80 empty rays.
        private void Choose(int depth, int start, int n)
        {
            if (depth == 20)
            {
                Leaves(n);
                return;
            }

            int last = available.Length - (20 - depth);
            for (int i = start; i <= last; i++)
            {
                int free = Shorten(depth, n, available[i]);
                Choose(depth + 1, i + 1, free);
            }
        }

        public string Run(int block)
        {
            Choose(0, 0, levels[0].Length);
            return JsonSerializer.Serialize(new { block, leaves, examined, lowWords, freeHistogram, masks = masks.Select(m => new[] { m.Item1.ToString("x"), m.Item2.ToString("x") }).OrderBy(x => x[0], StringComparer.Ordinal).ThenBy(x => x[1]) });
        }
    }

    public static void Run(string folder, int first, int stop)
    {
        for (int i = first; i < stop; i++)
        {
            var input = JsonSerializer.Deserialize<Input>(System.IO.File.ReadAllText(System.IO.Path.Combine(folder, "denniston-" + i + ".json")));
            for (int g = 0; g < 4; g++)
            {
                var path = System.IO.Path.Combine(folder, "denniston-result-" + i + "-" + g + ".json");
                if (System.IO.File.Exists(path))
                    continue;
                var result = new Scan(input, g).Run(g);
                System.IO.File.WriteAllText(path + ".tmp", result);
                System.IO.File.Move(path + ".tmp", path, true);
            }

            Console.WriteLine("Denniston degree-eight class " + (i + 1) + " complete");
        }
    }
}
