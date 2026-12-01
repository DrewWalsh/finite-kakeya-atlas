// Bound low coverage by first choosing a marked family of lines with no triple point.
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Text.Json;
using System.Threading.Tasks;

public static class ArcSpectrum
{
    private sealed class Data
    {
        public int order {get;set;}
        public int[][] centers {get;set;}
        public int[][] add {get;set;}
        public int[][] mul {get;set;}
    }

    private sealed class Search
    {
        private const int Infinity=128;
        private readonly int q, budget, n, arcSize, externalCap;
        private readonly bool maximumOnly;
        private readonly int[] chosen, occupied, pairMask, baseOccupancy;
        private readonly uint arc;
        private readonly int[][] points, through, fees, minimum, meet;
        public readonly long[] Counts;
        public readonly int[][] Examples;
        private readonly long limit;
        public long Nodes;
        public bool Complete=true;

        public Search(Data field,int[] marked,int limitDelta,long maxNodes,bool maximumOnly)
        {
            q=field.order; n=q+1; budget=limitDelta; limit=maxNodes;
            if (n >= 32 || limitDelta >= Infinity) throw new ArgumentOutOfRangeException();
            this.maximumOnly=maximumOnly;
            arcSize=marked.Length;
            externalCap=maximumOnly ? budget-2*(n-arcSize)+arcSize/2+2 : budget;
            pairMask=new int[q*n];
            baseOccupancy=new int[q*q];
            foreach(int d in marked)arc|=1u<<d;
            if((arc&7)!=7)throw new ArgumentException("The arc must contain the first three directions.");
            chosen=new int[n];
            occupied=new int[q*q];
            points=new int[q*n][];through=new int[q*q][];
            for(int p=0;p<q*q;p++)through[p]=new int[n];
            for(int d=0;d<n;d++)for(int b=0;b<q;b++){
                int id=q*d+b;
                points[id]=new int[q];
                for(int t=0;t<q;t++){
                    int x=d==0?b:t, y=d==0?t:field.add[field.mul[d-1][t]][b];
                    int point=q*x+y;
                    points[id][t]=point;through[point][d]=id;
                }
            }
            meet=new int[q*n][];
            for(int id=0;id<q*n;id++){
                meet[id]=new int[q*n];
                foreach(int p in points[id])foreach(int other in through[p])meet[id][other]=p;
            }
            fees=Enumerable.Range(0,n+1).Select(_=>new int[q*n]).ToArray();
            minimum=Enumerable.Range(0,n+1).Select(_=>new int[n]).ToArray();
            Counts=new long[budget+1];Examples=new int[budget+1][];
        }
        private void Add(int t,int id,uint missing,int delta,int ones)
        {
            int d=id/q;
            var next=fees[t+1];
            Array.Copy(fees[t],next,next.Length);
            foreach(int p in points[id])
                if(occupied[p]++>0)
                    foreach(int line in through[p])next[line]++;
            chosen[d]=id%q;
            uint nextMissing=missing & ~(1u<<d);
            if (maximumOnly && t+1 == arcSize)
            {
                // A line that misses every old double point would extend the marked arc.
                // For a line hitting one double point, record which two arc lines meet there.
                Array.Clear(pairMask,0,pairMask.Length);
                Array.Copy(occupied,baseOccupancy,occupied.Length);
                for(int point=0;point<occupied.Length;point++){
                    if(occupied[point]!=2)continue;
                    int pair=0;
                    foreach(int other in through[point]){
                        int e=other/q;
                        if(((arc>>e)&1)!=0 && chosen[e]==other%q)pair|=1<<e;
                    }
                    foreach(int other in through[point])if(next[other]==1)pairMask[other]=pair;
                }
                for(int other=0;other<next.Length;other++)if(next[other]==0)next[other]=Infinity;
            }
            else if(maximumOnly && t>=arcSize && pairMask[id]!=0)
            {
                for(int other=0;other<next.Length;other++){
                    if(other/q==d || (pairMask[id]&pairMask[other])==0)continue;
                    if(baseOccupancy[meet[id][other]]==0)next[other]=Infinity;
                }
            }
            Visit(t+1,nextMissing,delta,ones);
            foreach(int p in points[id])occupied[p]--;
        }
        private void Visit(int t,uint missing,int delta,int ones)
        {
            if(!Complete)return;
            if(limit>0 && Nodes>=limit){Complete=false;return;}
            Nodes++;
            if(missing==0){
                if(Counts[delta]++==0)Examples[delta]=(int[])chosen.Clone();
                return;
            }
            if(t<3)
            {
                // The first three marked directions are vertical, horizontal, and slope one.
                // An arc has nonconcurrent lines, so after translation its third intercept scales to one.
                Add(t,t*q+(t==2?1:0),missing,delta,ones);
                return;
            }
            uint required=missing & arc;
            uint nextDirections=required!=0 ? required : missing;
            // A maximum arc permits at most floor(k/2) unit-cost insertions.
            // With an arbitrary marked arc every current direction minimum suffices.
            int allowance=maximumOnly ? arcSize/2-ones : 0;
            int baseline=maximumOnly ? 2 : 0;
            if(allowance<0)return;
            int baseCost=0, discounted=0;
            var here=fees[t];var mins=minimum[t];
            for(uint rest=missing;rest!=0;rest&=rest-1){
                int d=BitOperations.TrailingZeroCount(rest),least=Infinity;
                for(int c=d*q;c<(d+1)*q;c++)least=Math.Min(least,here[c]);
                mins[d]=least;
                if(((required>>d)&1)!=0){
                    if(least!=0)return;
                }else{
                    if(least>externalCap)return;
                    baseCost+=Math.Max(baseline,least);
                    if(maximumOnly && least<=1)discounted++;
                }
            }
            int slack=budget-delta-baseCost+Math.Min(allowance,discounted);
            if(slack<0)return;
            int Bound(int d)
            {
                if (required!=0) return 0;
                int remainingDiscounts=discounted-(maximumOnly && mins[d]<=1 ? 1 : 0);
                return Math.Min(externalCap, budget-delta-baseCost+Math.Max(baseline,mins[d])
                    +Math.Min(allowance,remainingDiscounts));
            }
            int pick=-1,domain=q+1,bestWeight=-1;
            for(uint rest=nextDirections;rest!=0;rest&=rest-1){
                int d=BitOperations.TrailingZeroCount(rest),options=0,sum=0;
                int bound=Bound(d);
                for(int c=d*q;c<(d+1)*q;c++){
                    if(here[c]<=bound && (!maximumOnly || required!=0 || here[c]!=1 || allowance>0))options++;
                    sum+=Math.Min(here[c],q);
                }
                int weight=sum;
                if(options<domain || (options==domain&&weight>bestWeight)){
                    domain=options;pick=d;bestWeight=weight;
                }
            }
            int upper=Bound(pick);
            int end=(pick+1)*q;
            for(int c=pick*q;c<end && Complete;c++)
            {
                int v=here[c];
                if(v>upper || (maximumOnly && required==0 && v==1 && allowance==0))continue;
                Add(t,c,missing,delta+v,ones+(maximumOnly && required==0 && v==1?1:0));
            }
        }
        public void Run(){Visit(0,(1u<<n)-1,0,0);}
    }

    public static string Count(string json,int limitDelta,int start,int count,long maxNodes,int threads,bool maximumOnly=false)
    {
        var f=JsonSerializer.Deserialize<Data>(json);
        int end=Math.Min(f.centers.Length,start+count);
        var rows=new object[end-start];
        Parallel.For(start,end,new ParallelOptions{MaxDegreeOfParallelism=threads},i=>{
            var s=new Search(f,f.centers[i],limitDelta,maxNodes,maximumOnly);
            s.Run();
            rows[i-start]=new {marked=f.centers[i],nodes=s.Nodes,complete=s.Complete,counts=s.Counts,examples=s.Examples};
        });
        return JsonSerializer.Serialize(new {order=f.order,limitDelta,maximumOnly,rows});
    }
}
