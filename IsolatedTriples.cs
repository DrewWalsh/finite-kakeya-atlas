using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

public sealed class IsolatedTriples
{
    public sealed class Input
    {
        public int q {get; set;}
        public int[][] lines {get; set;}
        public int[][] seeds {get; set;}
    }
    private readonly Input data;
    private readonly int n, words, budget, anchorCount;
    private readonly int[,] join;
    private readonly ulong[][] lineMask;
    private readonly int[] selected;
    private readonly ulong[][][] blocked;
    private readonly long[] stages;
    private long completions;
    private int[] example;

    public IsolatedTriples(Input input, int anchors, int bound)
    {
        data = input; n = data.lines.Length; words = (n+63)/64;
        anchorCount = 3*anchors + data.seeds[0].Length - 6; budget = bound < 0 ? (data.q-5)/2 : bound;
        selected = new int[data.q+1];
        join = new int[n,n];
        lineMask = new ulong[n][];
        for (int j=0;j<n;j++)
        {
            var mask=new ulong[words]; lineMask[j]=mask;
            foreach(int p in data.lines[j])
            {
                mask[p/64] |= 1UL<<(p%64);
                foreach(int t in data.lines[j]) if(t!=p) join[p,t]=j;
            }
        }
        stages=new long[anchors+1];
        blocked=new ulong[anchors+1][][];
        for(int j=0;j<anchors;j++)
        {
            blocked[j]=new ulong[n][];
            for(int x=0;x<n;x++) blocked[j][x]=new ulong[words];
        }
    }
    private void Finish(int k, int start, int cost, ulong[] free)
    {
        if(k==selected.Length) {completions++; if(example==null) example=(int[])selected.Clone(); return;}
        Span<int> seen=stackalloc int[n]; seen.Clear();
        for(int p=start;p<n;p++)
        {
            if((free[p/64] & (1UL<<(p%64)))==0) continue;
            int extra=0;
            bool valid=true;
            for(int i=0;i<k;i++)
            {
                int line=join[p,selected[i]];
                int old=seen[line];
                // Each anchored point already lies on its unique rich line.
                if(old==p+1 || old==-(p+1)) {extra++; if(old<0 || cost+extra>budget){valid=false;break;}}
                else seen[line]=i<anchorCount ? -(p+1) : p+1;
            }
            if(valid) {selected[k]=p;Finish(k+1,p+1,cost+extra,free);}
        }
    }
    private void Groups(int k, int groups, int firstLine, ulong[] free)
    {
        stages[groups]++;
        if(k==anchorCount) {Finish(k,0,groups + 2*(data.seeds[0].Length-6),free);return;}
        var remove=blocked[groups];
        Span<int> eligible=stackalloc int[32];
        var child=new ulong[words];
        for(int w=0;w<words;w++)
        for(ulong bits=free[w];bits!=0;bits&=bits-1)
        {
            int x=w*64+BitOperations.TrailingZeroCount(bits);
            Array.Clear(remove[x],0,words);
            for(int i=0;i<k;i++)
            {
                var mask=lineMask[join[x,selected[i]]];
                for(int j=0;j<words;j++)remove[x][j]|=mask[j];
            }
        }
        for(int line=firstLine;line<n;line++)
        {
            var mask=lineMask[line]; bool touches=false;
            for(int i=0;i<k;i++) if((mask[selected[i]/64]&(1UL<<(selected[i]%64)))!=0) {touches=true;break;}
            if(touches)continue;
            int total=0;
            foreach(int p in data.lines[line]) if((free[p/64]&(1UL<<(p%64)))!=0) eligible[total++]=p;
            for(int i=0;i<total;i++) for(int j=i+1;j<total;j++) for(int h=j+1;h<total;h++)
            {
                int x=eligible[i],y=eligible[j],z=eligible[h],left=0;
                for(int w=0;w<words;w++)
                {
                    child[w]=free[w]&~(mask[w]|remove[x][w]|remove[y][w]|remove[z][w]);
                    left+=BitOperations.PopCount(child[w]);
                }
                if(left<selected.Length-k-3)continue;
                selected[k]=x; selected[k+1]=y; selected[k+2]=z;
                Groups(k+3,groups+1,line+1,child);
            }
        }
    }
    public static void Run(string source,string destination,int anchors,int bound = -1)
    {
        var g=new IsolatedTriples(JsonSerializer.Deserialize<Input>(File.ReadAllText(source)),anchors,bound);
        foreach(var seed in g.data.seeds)
        {
            Array.Copy(seed,g.selected,seed.Length);
            var free=new ulong[g.words]; Array.Fill(free,ulong.MaxValue);
            if(g.n%64!=0)free[g.words-1]=(1UL<<(g.n%64))-1;
            for(int i=0;i<seed.Length;i++)for(int j=0;j<i;j++)
            {
                var line=g.lineMask[g.join[seed[i],seed[j]]];
                for(int w=0;w<g.words;w++)free[w]&=~line[w];
            }
            g.Groups(seed.Length,2,0,free);
        }
        File.WriteAllText(destination,JsonSerializer.Serialize(new {g.data.q,anchors,seeds=g.data.seeds.Length,g.stages,g.completions,g.example}));
        Console.WriteLine(destination+" "+g.completions+" completions");
    }
}
