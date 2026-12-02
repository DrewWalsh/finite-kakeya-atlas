using System;
using System.Linq;
using System.Collections.Generic;
using System.Numerics;
using System.Text.Json;

// Shorten the 84-dimensional binary shape code on four pinned and nine chosen zeros.
public static class NuclearHalfScan {
    public sealed class Input{
        public int n {get;set;}
        public int dim {get;set;}
        public int[] indices {get;set;}
        public int[][] pins {get;set;}
        public int[] planes {get;set;}
        public ulong[][] words {get;set;}
    }
    private struct Word {
        public ulong a,b,c,d,e,f;
        public int top;
        public Word(ulong[] x){
            a=x[0];b=x[1];c=x[2];d=x[3];e=x[4];f=x[5];top=0;
            top=(int)x[6];
        }
        public static Word operator^(Word v,Word w)=>new Word {
            a=v.a^w.a,b=v.b^w.b,c=v.c^w.c,d=v.d^w.d,e=v.e^w.e,f=v.f^w.f,top=v.top^w.top
        };
        public int At(int pos){
            if(pos==64)return top;
            ulong bit=1ul<<pos;
            return ((a&bit)!=0?1:0)|((b&bit)!=0?2:0)|((c&bit)!=0?4:0)|
                ((d&bit)!=0?8:0)|((e&bit)!=0?16:0)|((f&bit)!=0?32:0);
        }
        public ulong Support()=>a|b|c|d|e|f;
    }
    private sealed class Scan {
        private readonly Word[][] levels=new Word[14][];
        private readonly int[] available;
        private readonly int[] freeHistogram=new int[90];
        private long leaves,examined,lowWords;
        private readonly HashSet<(ulong,int)> masks=new HashSet<(ulong,int)>();
        private readonly bool[] decomposable=new bool[1<<21];
        private readonly int[] fixedZeros;
        public Scan(Input inp,int pin,int block) {
            foreach(int b in inp.planes)decomposable[b]=true;
            decomposable[0]=true;
            fixedZeros=inp.pins[pin];
            available=inp.indices.Where(x=>!fixedZeros.Contains(x)).Skip(block*20).Take(20).ToArray();
            for(int i=0;i<14;i++)levels[i]=new Word[inp.dim];
            for(int i=0;i<inp.dim;i++)levels[0][i]=new Word(inp.words[i]);
        }
        private int Shorten(int depth,int size,int pos) {
            Span<Word> pivots=stackalloc Word[6];
            Span<int> labels=stackalloc int[6];labels.Clear();
            var parent=levels[depth];var next=levels[depth+1];
            int n=0;
            for(int i=0;i<size;i++){
                Word v=parent[i];int sym=v.At(pos);
                while(sym!=0){
                    int j=BitOperations.TrailingZeroCount((uint)sym);
                    if(labels[j]==0){labels[j]=sym;pivots[j]=v;break;}
                    v^=pivots[j];sym^=labels[j];
                }
                if(sym==0)next[n++]=v;
            }
            return n;
        }
        private void Leaves(int dim){
            leaves++; freeHistogram[dim]++;
            Word v=default;
            var basis=levels[13];
            if(dim>=31)throw new Exception("Unexpected shortening dimension");
            int end=1<<dim;examined+=end-1;
            for(int seq=1;seq<end;seq++){
                v^=basis[BitOperations.TrailingZeroCount((uint)seq)];
                ulong support=v.Support();
                int extra=v.top==0?0:1;
                int weight=BitOperations.PopCount(support)+extra;
                if(weight>33||!decomposable[v.top])continue;
                if(weight<33)throw new Exception("Violation of the Vandermonde bound");
                masks.Add((support,extra));lowWords++;
            }
        }
        private void Choose(int depth,int start,int n){
            if(depth==13){Leaves(n);return;}
            int last=available.Length-(13-depth);
            for(int i=start;i<=last;i++){
                int free=Shorten(depth,n,available[i]);
                Choose(depth+1,i+1,free);
            }
        }
        public string Run(int pin,int block){
            int n=levels[0].Length;
            for(int d=0;d<4;d++)n=Shorten(d,n,fixedZeros[d]);
            Choose(4,0,n);
            return JsonSerializer.Serialize(new {pin,block,leaves,examined,lowWords,freeHistogram,masks=masks.Select(m=>new[]{m.Item1.ToString("x"),m.Item2.ToString()}).OrderBy(x=>x[0],StringComparer.Ordinal).ThenBy(x=>x[1])});
        }
    }
    public static string Run(string json,int pin,int block)=>new Scan(JsonSerializer.Deserialize<Input>(json),pin,block).Run(pin,block);
}
