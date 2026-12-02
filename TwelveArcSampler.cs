using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

public sealed class TwelveArcSampler
{
    public sealed class Input { public int[][] lines {get;set;} }
    public static void Run(string source, string dest, int attempts, int seed)
    {
        var lines=JsonSerializer.Deserialize<Input>(File.ReadAllText(source)).lines;
        int n=lines.Length, pieces=(n+63)/64;
        var join=new int[n,n]; var masks=new ulong[n][];
        for(int l=0;l<n;l++) {
            masks[l]=new ulong[pieces];
            foreach(int p in lines[l]) {
                masks[l][p/64]|=1UL<<(p%64);
                foreach(int t in lines[l]) if(t!=p) join[p,t]=l;
            }
        }
        var reps=new Dictionary<string,int[]>(); var rng=new Random(seed);
        var selected=new int[20];var free=new ulong[pieces];var cost=new int[n];var flags=new ulong[12];var lineType=new ulong[n];
        int twelve=0,round=0;
        for(;round<attempts && reps.Count<553;round++) {
            Array.Fill(free,ulong.MaxValue);free[pieces-1]=(1UL<<(n%64))-1;
            int k=0;
            while(k<=12) {
                int left=0;foreach(var w in free)left+=BitOperations.PopCount(w);
                if(left==0)break;
                int idx=rng.Next(left),j=0;
                for(;j<pieces && idx>=BitOperations.PopCount(free[j]);j++)idx-=BitOperations.PopCount(free[j]);
                ulong bits=free[j];while(idx-->0)bits&=bits-1;
                int p=j*64+BitOperations.TrailingZeroCount(bits);
                free[j]&=~(1UL<<(p%64));
                for(int i=0;i<k;i++){var line=masks[join[p,selected[i]]];for(int a=0;a<pieces;a++)free[a]&=~line[a];}
                selected[k++]=p;
            }
            if(k!=12)continue;
            twelve++; Array.Clear(cost,0,n);
            for(int i=0;i<k;i++)for(int j=0;j<i;j++)foreach(int x in lines[join[selected[i],selected[j]]])cost[x]++;
            // Five bits per occupancy count hold the full histogram on an eighteen-point line.
            for(int l=0;l<n;l++){ulong h=0;foreach(int x in lines[l])if(cost[x]<=6)h+=1UL<<(5*cost[x]);lineType[l]=h;}
            for(int i=0;i<k;i++){ulong sum=0;for(int j=0;j<k;j++)if(j!=i){ulong h=lineType[join[selected[i],selected[j]]];sum+=h*h+0x9e3779b97f4a7c15UL*h;}flags[i]=sum;}
            Array.Sort(flags);
            string key=string.Join(",",flags);if(!reps.ContainsKey(key))reps[key]=selected.Take(k).ToArray();
        }
        File.WriteAllText(dest,JsonSerializer.Serialize(new{round,twelve,classes=reps.Count,examples=reps.Values}));
        Console.WriteLine(round+" samples; "+twelve+" complete twelve-arcs; "+reps.Count+" distinct invariant values.");
    }
}
