using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

// Membership bits come after the shape parameters. Low-pivot elimination
// therefore exposes the exact projection onto membership without listing shapes.
public sealed class FourArcHalves
{
    public sealed class Form
    {
        public ulong kernel { get; set; }
        public int[] outside { get; set; }
        public uint insideH { get; set; }
        public uint outsideH { get; set; }
        public int constant { get; set; }
    }

    public sealed class Input
    {
        public int q { get; set; }
        public int modulus { get; set; }
        public int kernelBits { get; set; }
        public uint? controlInterior { get; set; }
        public uint? controlExterior { get; set; }
        public int normal { get; set; }
        public int[] inside { get; set; }
        public int[] outside { get; set; }
        public int[] bvalues { get; set; }
        public Form[][] pins { get; set; }
        public Form[][] local { get; set; }
        public Form[] tile { get; set; }
        public Form[] balance { get; set; }
    }

    private readonly struct Word
    {
        public readonly ulong Low, High;
        public Word(ulong low, ulong high) { Low = low; High = high; }
        public static Word operator ^(Word a, Word b) => new Word(a.Low ^ b.Low, a.High ^ b.High);
        public static Word Bit(int i) => i < 64 ? new Word(1UL << i, 0) : new Word(0, 1UL << (i - 64));
        public bool Empty => (Low | High) == 0;
    }

    private sealed class Equations
    {
        public readonly Word[] Rows = new Word[127];
        private readonly int[] trail = new int[127];
        public int Depth { get; private set; }

        public bool Add(Word word)
        {
            while (word.Low != 0)
            {
                int i = BitOperations.TrailingZeroCount(word.Low);
                if (Rows[i].Low == 0) return Insert(i, word);
                word ^= Rows[i];
            }
            while ((word.High & 0x7fffffffffffffffUL) != 0)
            {
                int i = 64 + BitOperations.TrailingZeroCount(word.High);
                if (Rows[i].High == 0) return Insert(i, word);
                word ^= Rows[i];
            }
            return word.High == 0;  // The remaining high bit is the right-hand side.
        }

        private bool Insert(int pivot, Word word)
        {
            Rows[pivot] = word;
            trail[Depth++] = pivot;
            return true;
        }

        public bool Add(Word[] rows)
        {
            foreach (var row in rows) if (!Add(row)) return false;
            return true;
        }

        public void Restore(int depth)
        {
            while (Depth > depth) Rows[trail[--Depth]] = default;
        }
    }

    private readonly Input input;
    private readonly int q, degree, width, half, target, k, shapeBits, cutoff, first, stop;
    private readonly int[] chosen, branchOrder, exteriorValues, values, weights, beta;
    private readonly int[,] translates, multiply, powers;
    private readonly int[] inverse, square, trace, root;
    private readonly uint[] characters;
    private readonly Word[][] absent, present;
    private readonly Equations system = new Equations();
    private readonly List<object> hits = new List<object>();
    private uint exteriorMask;
    private long nodes, projections, leaves, weightsChecked, maximalChecked;
    private int prefixes, processed, controlSeen;

    private FourArcHalves(Input input, int k, int first, int stop, int cutoff, bool reverse)
    {
        this.input = input;
        this.k = k;
        this.first = first;
        this.stop = stop;
        this.cutoff = cutoff;
        q = input.q;
        degree = BitOperations.Log2((uint)q);
        width = degree - 1;
        half = q / 4;
        target = q / 8;
        shapeBits = input.kernelBits + width * k;
        if (shapeBits + half >= 127 || half > 32 || input.inside.Length != half)
            throw new ArgumentException("The field and shortening exceed the packed system.");
        chosen = new int[k];
        exteriorValues = new int[k];
        values = new int[target];
        weights = new int[target];
        beta = new int[target];
        branchOrder = Enumerable.Range(0, half).OrderBy(i => new Random(i * 573 + 139).Next()).ToArray();
        if (reverse) Array.Reverse(branchOrder);

        var indices = new int[q / 2];
        for (int i = 0; i < half; i++) indices[input.outside[i]] = i;
        translates = new int[half, half];
        for (int i = 0; i < half; i++)
            for (int j = 0; j < half; j++)
                translates[i,j] = indices[input.outside[j] ^ input.outside[0] ^ input.outside[i]];

        multiply = new int[q,q];
        powers = new int[q,q];
        inverse = new int[q];
        square = new int[q];
        trace = new int[q];
        root = new int[q];
        for (int a = 0; a < q; a++)
            for (int b = 0; b < q; b++)
                multiply[a,b] = FieldProduct(a, b);
        for (int a = 0; a < q; a++)
        {
            powers[a,0] = 1;
            for (int j = 1; j < q; j++) powers[a,j] = multiply[powers[a,j-1], a];
            inverse[a] = powers[a,q-2];
            square[a] = multiply[a,a];
            if ((a & 1) == 0) root[a ^ square[a]] = a;
            for (int j = 0; j < degree; j++) trace[a] ^= powers[a,1 << j];
        }
        absent = new Word[half][];
        present = new Word[half][];
        characters = new uint[q / 2];
        for (int c = 1; c < q / 2; c++)
            for (int j = 0; j < half; j++)
                if ((BitOperations.PopCount((uint)(c & input.inside[j])) & 1) != 0)
                    characters[c] |= 1u << j;
    }

    private int FieldProduct(int a, int b)
    {
        int result = 0;
        while (b != 0)
        {
            if ((b & 1) != 0) result ^= a;
            b >>= 1;
            a <<= 1;
            if ((a & q) != 0) a ^= input.modulus;
        }
        return result;
    }

    private Word Pack(Form f)
    {
        UInt128 bits = f.kernel;
        for (int i = 0; i < k; i++)
            bits |= (UInt128)(uint)f.outside[chosen[i]] << (input.kernelBits + width * i);
        bits |= (UInt128)f.insideH << shapeBits;
        ulong high = (ulong)(bits >> 64);
        if (((BitOperations.PopCount(f.outsideH & exteriorMask) ^ f.constant) & 1) != 0)
            high |= 1UL << 63;
        return new Word((ulong)bits, high);
    }

    private bool Add(Form[] forms)
    {
        foreach (var f in forms) if (!system.Add(Pack(f))) return false;
        return true;
    }

    private void ChooseExterior(int start, int depth, uint mask)
    {
        if (depth == k) { SearchExterior(mask); return; }
        for (int i = start; i <= half - (k - depth); i++)
        {
            chosen[depth] = i;
            ChooseExterior(i + 1, depth + 1, mask | (1u << i));
        }
    }

    private void SearchExterior(uint mask)
    {
        // Every translate through the first exterior position is compared.
        for (int i = 0; i < k; i++)
        {
            uint translate = 0;
            for (int j = 0; j < k; j++) translate |= 1u << translates[chosen[i], chosen[j]];
            if (translate < mask) return;
        }
        int id = prefixes++;
        if (id < first || id >= stop) return;
        processed++;
        if (input.controlExterior.HasValue && mask != input.controlExterior.Value) return;
        exteriorMask = mask;
        for (int j = 0; j < k; j++) exteriorValues[j] = input.bvalues[input.outside[chosen[j]]];

        if (q == 128 && k == 6)
        {
            // Six points on the lighter side must span the affine five-space.
            for (int c = 1; c < q / 2; c++)
            {
                if (c == input.normal) continue;
                int n = 0;
                foreach (int j in chosen) n += BitOperations.PopCount((uint)(input.outside[j] & c)) & 1;
                if (n == 0 || n == 6) return;
            }
        }
        system.Restore(0);
        if (!Add(input.tile) || (q == 128 && k == 6 && !Add(input.balance))) return;
        foreach (int j in chosen) if (!Add(input.local[input.outside[j]])) return;

        for (int i = 0; i < half; i++)
        {
            int site = input.inside[i];
            Word bit = Word.Bit(shapeBits + i);
            absent[i] = new Word[1 + width];
            absent[i][0] = bit;
            for (int j = 0; j < width; j++) absent[i][j+1] = Pack(input.pins[site][j]);
            present[i] = new Word[1 + degree];
            present[i][0] = bit ^ Word.Bit(127);
            for (int j = 0; j < degree; j++) present[i][j+1] = Pack(input.local[site][j]);
        }
        Branch(0, 0);
    }

    private void Branch(int depth, int occupied)
    {
        nodes++;
        int free = 0;
        for (int j = 0; j < half; j++) if (system.Rows[shapeBits+j].Empty) free++;
        if (free <= cutoff || depth == half) { EnumerateProjection(free); return; }
        int i = branchOrder[depth], mark = system.Depth;
        if (half - depth > target - k - occupied && system.Add(absent[i])) Branch(depth + 1, occupied);
        system.Restore(mark);
        if (occupied < target - k && system.Add(present[i])) Branch(depth + 1, occupied + 1);
        system.Restore(mark);
    }

    private uint MembershipBits(Word row)
    {
        return shapeBits >= 64 ? (uint)(row.High >> (shapeBits - 64)) :
            (uint)((row.Low >> shapeBits) | (row.High << (64 - shapeBits)));
    }

    private void EnumerateProjection(int dimension)
    {
        projections++;
        uint origin = 0;
        var basis = new uint[dimension];
        int used = 0;
        for (int i = half - 1; i >= 0; i--)
        {
            Word row = system.Rows[shapeBits+i];
            uint bit = 1u << i;
            if (row.Empty) { basis[used++] = bit; continue; }
            uint coefficients = MembershipBits(row);
            if (((BitOperations.PopCount(origin & coefficients) ^ (int)(row.High >> 63)) & 1) != 0)
                origin |= bit;
            for (int j = 0; j < used; j++)
                if ((BitOperations.PopCount(basis[j] & coefficients) & 1) != 0) basis[j] |= bit;
        }
        uint interior = origin;
        for (int x = 0; x < (1 << dimension); x++)
        {
            if (x != 0) interior ^= basis[BitOperations.TrailingZeroCount((uint)x)];
            leaves++;
            if (BitOperations.PopCount(interior) != target - k) continue;
            weightsChecked++;
            if (k >= 3 && !IsMaximalHalf(interior)) continue;
            maximalChecked++;
            if (input.controlInterior.HasValue && interior == input.controlInterior.Value) controlSeen++;
            Array.Copy(exteriorValues, values, k);
            int idx = k;
            for (uint w = interior; w != 0; w &= w - 1)
                values[idx++] = input.bvalues[input.inside[BitOperations.TrailingZeroCount(w)]];
            CheckSupport(interior);
        }
    }

    private bool IsMaximalHalf(uint interior)
    {
        for (int c = 1; c < q / 2; c++)
        {
            if (c == input.normal) continue;
            int total = BitOperations.PopCount(interior & characters[c]);
            foreach (int j in chosen) total += BitOperations.PopCount((uint)(c & input.outside[j])) & 1;
            if (total < k || total > target - k) return false;
        }
        return true;
    }

    private void CheckSupport(uint interior)
    {
        for (int i = 0; i < target; i++)
        {
            int product = 1;
            for (int j = 0; j < target; j++) if (i != j) product = multiply[product, values[i] ^ values[j]];
            weights[i] = inverse[product];
        }
        int fixedScale = -1;
        for (int i = 0; i < target; i++)
        {
            int left = 0, right = 1 ^ square[weights[i]];
            for (int j = 0; j < target; j++) if (i != j)
            {
                int reciprocal = inverse[values[i] ^ values[j]];
                left ^= reciprocal;
                right ^= multiply[reciprocal, square[weights[j]]];
            }
            if (right == 0) { if (left != 0) return; continue; }
            int scale = multiply[left, inverse[right]];
            if (fixedScale >= 0 && scale != fixedScale) return;
            fixedScale = scale;
        }
        for (int s = 1; s < q; s++)
        {
            if ((fixedScale >= 0 && fixedScale != s) || trace[s] != 0) continue;
            int lambda = square[s];
            bool split = true;
            for (int i = 0; i < target; i++)
            {
                int w = weights[i];
                beta[i] = multiply[lambda, square[square[w]]];
                if (trace[beta[i]] != 0) { split = false; break; }
            }
            if (split && GlobalMoments(lambda))
                hits.Add(new { exterior = exteriorMask, interior, lambda,
                               B = (int[])values.Clone(), beta = (int[])beta.Clone() });
        }
    }

    private bool GlobalMoments(int lambda)
    {
        for (int gap = 1; gap <= degree / 2; gap++)
        {
            int e = 1 + (1 << gap), cap = q - 1 - e;
            int t = root[lambda], targetMoment = 1 ^ powers[t,e] ^ powers[t ^ 1,e];
            for (int j = 0; j <= cap; j++) if ((j & e) == 0)
            {
                int sum = j == cap ? targetMoment : 0;
                for (int i = 0; i < target; i++)
                {
                    int a = root[values[i]], v = root[beta[i]];
                    sum ^= multiply[powers[a,j] ^ powers[a ^ 1,j], 1 ^ powers[v,e] ^ powers[v ^ 1,e]];
                }
                if (sum != 0) return false;
            }
        }
        return true;
    }

    public static void Run(string inputPath, string outputPath, int k, int first = 0,
                           int stop = Int32.MaxValue, int cutoff = 4, bool reverse = false)
    {
        var input = JsonSerializer.Deserialize<Input>(File.ReadAllText(inputPath));
        if (k < 0 || k > input.q / 16 || cutoff < 0 || cutoff > 16) throw new ArgumentOutOfRangeException();
        var s = new FourArcHalves(input, k, first, stop, cutoff, reverse);
        if (k == 0) s.SearchExterior(0);
        else { s.chosen[0] = 0; s.ChooseExterior(1, 1, 1); }
        var record = new { normal = input.normal, k, first, stop, cut = cutoff, totalPrefixes = s.prefixes,
            processed = s.processed, nodes = s.nodes, projections = s.projections, leaves = s.leaves,
            weights = s.weightsChecked, maximal = s.maximalChecked, shapePass = s.hits.Count, hits = s.hits, controlSeen = s.controlSeen };
        File.WriteAllText(outputPath, JsonSerializer.Serialize(record));
        Console.WriteLine("q={0}, half {1}, exterior {2}, prefixes {3}, supports checked {4}, passing {5}",
                          input.q, input.normal, k, s.processed, s.maximalChecked, s.hits.Count);
    }
}
