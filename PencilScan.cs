// Count completions of a largest pencil when only a few landings may coincide.
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Text.Json;
using System.Threading.Tasks;

public static class PencilScan
{
    private sealed class Input
    {
        public int order { get; set; }
        public int[][] centers { get; set; }
        public int[][] add { get; set; }
        public int[][] mul { get; set; }
        public int[] neg { get; set; }
        public int[] inv { get; set; }
    }

    private sealed class Search
    {
        private const int Forbidden = 128;
        private readonly int q, k, n, maximum, budget;
        private readonly int[] free, intercepts, occupied;
        private readonly int[][] points, rayPoints, through, cost, minima;
        public readonly long[] Counts;
        public readonly int[][] Examples;
        public long Nodes;

        public Search(Input plane, int[] centers, int limit)
        {
            q = plane.order;
            maximum = centers.Length;
            budget = limit;
            free = Enumerable.Range(0, q+1).Except(centers).ToArray();
            k = free.Length;
            n = q-1;
            if (k >= 31 || budget >= Forbidden) throw new ArgumentOutOfRangeException();
            intercepts = new int[q+1];
            occupied = new int[q*q];
            points = new int[k*n][];
            rayPoints = new int[k*n][];
            var linesAt = Enumerable.Range(0, q*q).Select(_ => new List<int>()).ToArray();
            foreach (int d in centers)
                for (int t = 0; t < q; t++)
                    occupied[d == 0 ? t : q*t + plane.mul[d-1][t]]++;
            for (int j = 0; j < k; j++)
            {
                int d = free[j];
                for (int b = 1; b < q; b++)
                {
                    int candidate = j*n + b-1;
                    points[candidate] = new int[q];
                    var targets = rayPoints[candidate] = Enumerable.Repeat(-1, k).ToArray();
                    for (int t = 0; t < q; t++)
                    {
                        int x = d == 0 ? b : t;
                        int y = d == 0 ? t : plane.add[plane.mul[d-1][x]][b];
                        int p = q*x+y;
                        points[candidate][t] = p;
                        linesAt[p].Add(candidate);
                        int radial = x == 0 ? 0 : 1 + plane.mul[y][plane.inv[x]];
                        int r = Array.IndexOf(free, radial);
                        if (r >= 0) targets[r] = p;
                    }
                }
            }
            through = linesAt.Select(v => v.ToArray()).ToArray();
            cost = Enumerable.Range(0, k+1).Select(_ => new int[k*n]).ToArray();
            minima = Enumerable.Range(0, k+1).Select(_ => new int[k]).ToArray();
            Counts = new long[budget+1];
            Examples = new int[budget+1][];
        }

        private void Add(int depth, int candidate, uint left, int loss)
        {
            int j = candidate/n;
            int[] next = cost[depth+1];
            Array.Copy(cost[depth],next,next.Length);
            // Each landing is a nonzero point of a missing ray. Its first occupation
            // raises the future repetition cost for every other line through it.
            foreach (int point in rayPoints[candidate])
                if (point >= 0 && occupied[point] == 0)
                    foreach (int other in through[point]) next[other]++;
            foreach (int p in points[candidate])
            {
                if (++occupied[p] == maximum)
                    foreach (int other in through[p]) next[other] |= Forbidden;
            }
            intercepts[free[j]] = candidate%n+1;
            Visit(depth+1, left & ~(1u << j), loss);
            foreach (int p in points[candidate]) occupied[p]--;
        }

        private void Visit(int depth, uint left, int loss)
        {
            Nodes++;
            if (left == 0)
            {
                if (Counts[loss]++ == 0) Examples[loss] = (int[])intercepts.Clone();
                return;
            }
            var fees = cost[depth];
            var mins = minima[depth];
            int remaining = budget-loss;
            for (uint rest = left; rest != 0; rest &= rest-1)
            {
                int j = BitOperations.TrailingZeroCount(rest);
                int minimum = Forbidden;
                for (int c = j*n; c < (j+1)*n; c++) minimum = Math.Min(minimum,fees[c]);
                mins[j] = minimum;
                remaining -= minimum;
                if (remaining < 0) return;
            }
            int choice = -1, bestDomain = n+1, bestSum = -1;
            for (uint rest = left; rest != 0; rest &= rest-1)
            {
                int j = BitOperations.TrailingZeroCount(rest), options=0, sum=0;
                int high = mins[j]+remaining;
                for (int c=j*n; c<(j+1)*n; c++)
                {
                    if (fees[c] <= high) options++;
                    sum += Math.Min(fees[c],n);
                }
                if (options < bestDomain || (options == bestDomain && sum > bestSum))
                {
                    choice=j; bestDomain=options; bestSum=sum;
                }
            }
            for (int c=choice*n; c<(choice+1)*n; c++)
                if (fees[c] <= mins[choice]+remaining)
                    Add(depth,c,left,loss+fees[c]);
        }

        public void Run()
        {
            // Common scaling makes the first noncentral intercept one.
            Add(0,0,(1u<<k)-1,0);
        }
    }

    public static string Count(string json, int budget, int threads)
    {
        var plane=JsonSerializer.Deserialize<Input>(json);
        var rows=new object[plane.centers.Length];
        Parallel.For(0, rows.Length, new ParallelOptions{MaxDegreeOfParallelism=threads}, i =>
        {
            var search=new Search(plane,plane.centers[i],budget);
            search.Run();
            rows[i]=new {centers=plane.centers[i],nodes=search.Nodes,counts=search.Counts,examples=search.Examples};
        });
        return JsonSerializer.Serialize(new {order=plane.order,maximum=plane.centers[0].Length,budget,rows});
    }
}
