using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.Json;

public sealed class NucleusPencils
{
    public sealed class Input
    {
        public int q { get; set; }
        public int[][] lines { get; set; }
        public int[][][] rows { get; set; }
        public int[] axes { get; set; }
        public bool[] conic { get; set; }
    }
    public sealed class Case
    {
        public int nuclei { get; set; }
        public int deficit { get; set; }
        public long count { get; set; }
        public int[] example { get; set; }
    }

    private readonly Input data;
    private readonly int[,] join;
    private readonly int[] marked, seen, price, rowOrder;
    private readonly int budget;
    private int epoch;
    private long nodes, sets;
    private readonly Dictionary<(int,int),Case> cases = new();

    private NucleusPencils(Input geometry, int limit)
    {
        data=geometry; budget=limit;
        int n=data.lines.Length;
        join=new int[n,n]; seen=new int[n];
        for(int i=0;i<n;i++)
            foreach(int p in data.lines[i])
                foreach(int z in data.lines[i]) join[p,z]=i;
        marked=new int[data.q+1];
        Array.Copy(data.axes,marked,3);
        price = new int[n];
        rowOrder = Enumerable.Range(0, data.rows.Length).ToArray();
    }
    private int Excess(int p,int size)
    {
        if(epoch==int.MaxValue){ Array.Clear(seen,0,seen.Length); epoch=0; }
        epoch++;
        int repeats=0;
        for(int i=0;i<size;i++)
        {
            if(marked[i]==p) continue;
            int line=join[p,marked[i]];
            if(seen[line]==epoch) repeats++;
            else seen[line]=epoch;
        }
        return repeats;
    }
    private void Record(int deficit)
    {
        int c=0;
        Span<int> excess=stackalloc int[marked.Length];
        for(int i=0;i<marked.Length;i++)
        {
            excess[i]=Excess(marked[i],marked.Length);
            if(excess[i]==0)c++;
        }
        if(c<3)throw new InvalidDataException("A distinguished nucleus was lost.");
        for(int i=0;i<marked.Length;i++)
        {
            int t=excess[i];
            if(t==0 && !data.conic[marked[i]])throw new InvalidDataException("Nucleus left the conic.");
            if(t>0 && c>(data.conic[marked[i]]?t+1:2*(t+1)))throw new InvalidDataException("Local bound failed.");
        }
        if(c >= 4)
        {
            for(int i=0;i<marked.Length;i++)
            {
                if(excess[i]!=1) continue;
                for(int j=i+1;j<marked.Length;j++)
                {
                    if(excess[j]!=1) continue;
                    int line=join[marked[i],marked[j]];
                    for(int h=j+1;h<marked.Length;h++)
                        if(excess[h]==1 && join[marked[i],marked[h]]==line)
                            throw new InvalidDataException("An isolated triple passed four nuclei.");
                }
            }
            if(c==4 && 5*deficit<2*(data.q-3)) throw new InvalidDataException("Four-nucleus deficit bound failed.");
        }
        if(c>=5 && deficit>0 && 3*deficit<2*(data.q-5))throw new InvalidDataException("Deficit bound failed.");
        if(!cases.TryGetValue((c,deficit),out var entry))
        {
            entry=new Case{nuclei=c,deficit=deficit,example=(int[])marked.Clone()};
            cases.Add((c,deficit),entry);
        }
        entry.count++;sets++;
    }
    private void Search(int index,uint usedY,uint usedSlope,int cost)
    {
        nodes++;
        if(index==data.rows.Length){Record(cost);return;}
        foreach(var choice in data.rows[index])
        {
            uint y=1u<<choice[0], slope=1u<<choice[1];
            if((usedY&y)!=0||(usedSlope&slope)!=0)continue;
            int next=cost+Excess(choice[2],index+3);
            if(next>budget)continue;
            marked[index+3]=choice[2];
            Search(index+1,usedY|y,usedSlope|slope,next);
        }
    }

    // Each future addition costs at least its price against the marks already chosen.
    // Every unused row, y-coordinate and slope must occur exactly once.
    private void Bounded(int index, uint usedY, uint usedSlope, int cost)
    {
        nodes++;
        if(index == rowOrder.Length) { Record(cost); return; }
        int left = budget - cost, q = data.q;
        Span<int> yMin = stackalloc int[q];
        Span<int> slopeMin = stackalloc int[q];
        yMin.Fill(left + 1);
        slopeMin.Fill(left + 1);
        int rowSum = 0, best = index, bestSize = int.MaxValue, bestMin = 0;
        for(int i=index; i<rowOrder.Length; i++)
        {
            int rowMin = left + 1, available = 0;
            foreach(var choice in data.rows[rowOrder[i]])
            {
                int y=choice[0], slope=choice[1], v=price[choice[2]];
                if((usedY & (1u<<y))!=0 || (usedSlope & (1u<<slope))!=0 || v>left) continue;
                available++;
                rowMin=Math.Min(rowMin,v);
                yMin[y]=Math.Min(yMin[y],v);
                slopeMin[slope]=Math.Min(slopeMin[slope],v);
            }
            rowSum += rowMin;
            if(available==0 || rowSum>left) return;
            if(available<bestSize || (available==bestSize && rowMin>bestMin))
            {
                best=i; bestSize=available; bestMin=rowMin;
            }
        }
        int ySum=0, slopeSum=0;
        for(int a=1; a<q; a++)
        {
            if((usedY & (1u<<a))==0) ySum+=yMin[a];
            if((usedSlope & (1u<<a))==0) slopeSum+=slopeMin[a];
        }
        if(ySum>left || slopeSum>left) return;
        (rowOrder[index],rowOrder[best])=(rowOrder[best],rowOrder[index]);
        Span<int> changed=stackalloc int[q+1];
        foreach(var choice in data.rows[rowOrder[index]])
        {
            int y=choice[0], slope=choice[1], p=choice[2], v=price[p];
            if((usedY & (1u<<y))!=0 || (usedSlope & (1u<<slope))!=0) continue;
            if(rowSum-bestMin+v>left || ySum-yMin[y]+v>left || slopeSum-slopeMin[slope]+v>left) continue;
            int count=0;
            for(int j=0; j<index+3; j++)
            {
                int line=join[p,marked[j]];
                if(changed.Slice(0,count).Contains(line)) continue;
                changed[count++]=line;
                foreach(int z in data.lines[line]) price[z]++;
            }
            marked[index+3]=p;
            Bounded(index+1,usedY|(1u<<y),usedSlope|(1u<<slope),cost+v);
            for(int j=0; j<count; j++)
                foreach(int z in data.lines[changed[j]]) price[z]--;
        }
        (rowOrder[index],rowOrder[best])=(rowOrder[best],rowOrder[index]);
    }

    public static void Run(string input,string output,int limit=-1,bool bounded=false)
    {
        var geometry=JsonSerializer.Deserialize<Input>(File.ReadAllText(input));
        if(geometry.q>=32 || geometry.q%2==0)throw new ArgumentOutOfRangeException("Expected an odd prime power below 32.");
        var search=new NucleusPencils(geometry,limit<0?geometry.q*(geometry.q-1)/2:limit);
        if(bounded)
        {
            // Exactly 1 is absent among y values. Find the single nonzero slope
            // omitted by the prepared rows; this also works in extension fields.
            uint slopes=0;
            foreach(var row in geometry.rows)
                foreach(var choice in row) slopes |= 1u<<choice[1];
            uint nonzero=(1u<<geometry.q)-2;
            search.Bounded(0,1u<<1,nonzero & ~slopes,0);
        }
        else search.Search(0,0,0,0);
        var rows=search.cases.Values.OrderBy(c=>c.nuclei).ThenBy(c=>c.deficit);
        File.WriteAllText(output,JsonSerializer.Serialize(new{geometry.q,through=search.budget,search.nodes,search.sets,cases=rows}));
        Console.WriteLine($"{geometry.q}: {search.sets} normalized sets, {search.nodes} partial assignments");
    }
}
