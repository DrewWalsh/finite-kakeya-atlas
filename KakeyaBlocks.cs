// Finish partial line sets grouped by their symmetries. The final two directions
// are precomputed together, so the inner loop counts actual unions of points.
using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text.Json;
using System.Threading.Tasks;

public sealed class KakeyaBlocks
{
    private sealed class Prefix
    {
        public int[] intercepts { get; set; }
        public long weight { get; set; }
    }
    private sealed class Book
    {
        public int order { get; set; }
        public int[] directions { get; set; }
        public Prefix[] prefixes { get; set; }
    }
    private sealed class Worker
    {
        public readonly long[] Counts;
        public readonly int[][] Examples;
        private readonly int q, cutoff;
        private readonly int[] free, occupied;
        private readonly ulong[] masks0,masks1,masks2,ending0,ending1,ending2;

        public Worker(int order, int[] fixedDirections)
        {
            q=order;
            free=Enumerable.Range(0,q+1).Except(fixedDirections).ToArray();
            cutoff=free.Length-2;
            if(cutoff<0)throw new ArgumentException("At least two free directions are required.");
            occupied=new int[q+1]; Counts=new long[q*q+1]; Examples=new int[q*q+1][];
            int length=q*(q+1);
            masks0=new ulong[length]; masks1=new ulong[length]; masks2=new ulong[length];
            for(int x=0;x<q;x++)
                for(int y=0;y<q;y++)
                    for(int direction=0;direction<=q;direction++)
                    {
                        int b=direction==0?x:((y-(direction-1)*x)%q+q)%q;
                        int p=q*x+y, index=direction*q+b;
                        ulong[] bank=p<64?masks0:p<128?masks1:masks2;
                        bank[index]|=1UL<<(p%64);
                    }
            ending0=Ends(masks0);ending1=Ends(masks1);ending2=Ends(masks2);
        }
        private ulong[] Ends(ulong[] masks)
        {
            var pairs=new ulong[q*q];
            for(int i=0;i<q;i++)for(int j=0;j<q;j++)
                pairs[i*q+j]=masks[free[cutoff]*q+i]|masks[free[cutoff+1]*q+j];
            return pairs;
        }
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private void Emit(int size,int pair)
        {
            if(Counts[size]++!=0)return;
            occupied[free[cutoff]]=pair/q;
            occupied[free[cutoff+1]]=pair%q;
            Examples[size]=(int[])occupied.Clone();
        }
        private void Visit(int index,ulong a,ulong b,ulong c)
        {
            if(index==cutoff)
            {
                if(q*q<=128)
                    for(int pair=0;pair<ending0.Length;pair++)
                        Emit(BitOperations.PopCount(a|ending0[pair])+BitOperations.PopCount(b|ending1[pair]),pair);
                else
                    for(int pair=0;pair<ending0.Length;pair++)
                        Emit(BitOperations.PopCount(a|ending0[pair])+BitOperations.PopCount(b|ending1[pair])
                            +BitOperations.PopCount(c|ending2[pair]),pair);
                return;
            }
            int d=free[index],start=d*q;
            for(int h=0;h<q;h++){
                occupied[d]=h;Visit(index+1,a|masks0[start+h],b|masks1[start+h],c|masks2[start+h]);
            }
        }
        public void Finish(int[] dirs,int[] bs)
        {
            ulong a=0,b=0,c=0;
            for(int i=0;i<dirs.Length;i++){
                int d=dirs[i],index=d*q+bs[i];occupied[d]=bs[i];
                a|=masks0[index];b|=masks1[index];c|=masks2[index];
            }
            Visit(0,a,b,c);
        }
    }

    public static string Count(string json,int threads)
    {
        var book=JsonSerializer.Deserialize<Book>(json);
        int q=book.order;
        if(q<5||q>13||threads<1)throw new ArgumentException("Unsupported order or worker count.");
        var completed=new Worker[book.prefixes.Length];
        Parallel.For(0,book.prefixes.Length,new ParallelOptions{MaxDegreeOfParallelism=threads},i=>{
            var prefix=book.prefixes[i];
            var worker=new Worker(q,book.directions);
            worker.Finish(book.directions,prefix.intercepts);
            completed[i]=worker;
        });
        var counts=new long[q*q+1];var witnesses=new int[q*q+1][];
        for(int i=0;i<completed.Length;i++)
            for(int size=0;size<counts.Length;size++)
            {
                counts[size]=checked(counts[size]+book.prefixes[i].weight*completed[i].Counts[size]);
                if(witnesses[size]==null)witnesses[size]=completed[i].Examples[size];
            }
        var results=new List<object>();
        for(int size=0;size<counts.Length;size++)
            if(counts[size]!=0)results.Add(new{size,presentations=counts[size],intercepts=witnesses[size]});
        return JsonSerializer.Serialize(new {order=q,results});
    }
}
