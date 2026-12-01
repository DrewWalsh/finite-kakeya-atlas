// Check the field moments on eleven triples of projective directions.
using System;
using System.Collections.Generic;
using System.Numerics;
using System.Text.Json;

public static class ArcRotations
{
    public sealed class Input {
        public int[][][] matrices {get;set;}
        public int[][][] off {get;set;}
        public int[] logs {get;set;}
        public int[] exp {get;set;}
        public int[] sigmas {get;set;}
        public int[][] mul {get;set;}
        public int[] inv {get;set;}
    }

    private sealed class Search {
        private const int N=43,K=11;
        private const ulong Mask=(1ul<<N)-1;
        private readonly Input f;
        private readonly int[] cube=new int[128], root=new int[128], gap=new int[K+1];
        private readonly bool[] valid=new bool[128];
        private readonly uint[] compat=new uint[128];
        private readonly ulong[,,] perm=new ulong[14,5,512];
        private readonly List<ulong> singular=new List<ulong>(),survivors=new List<ulong>();
        private long necklaces,representatives,firstSingular,nontrivialSingular;
        private readonly List<ulong> bothNontrivial=new List<ulong>();
        private readonly bool reflections;
        public Search(Input input, bool reflection) {
            f=input;reflections=reflection;
            foreach(int s in f.sigmas)valid[s]=true;
            for(int x=0;x<128;x++){
                cube[x]=f.mul[f.mul[x][x]][x];root[cube[x]]=x;
                for(int k=0;k<f.sigmas.Length;k++)
                    if(valid[f.mul[f.sigmas[k]][x]])compat[x]|=1u<<k;
            }
            for(int j=0,mult=1;j<14;j++,mult=(2*mult)%N)
                for(int b=0;b<5;b++)
                    for(int a=1;a<512;a++){
                        int t=BitOperations.TrailingZeroCount((uint)a)+9*b;
                        perm[j,b,a]=perm[j,b,a&(a-1)]|(1ul<<((mult*t)%N));
                    }
        }
        private static ulong Rotate(ulong x,int by) {
            return ((x>>by)|(x<<(N-by)))&Mask;
        }
        private static ulong Least(ulong x) {
            ulong best=x;
            for(ulong v=x;v!=0;v&=v-1){
                ulong t=Rotate(x,BitOperations.TrailingZeroCount(v));
                if(t<best)best=t;
            }
            return best;
        }
        private bool Earlier(ulong x,ulong best) {
            for(int j=1;j<14;j++){
                ulong y=perm[j,0,(int)(x&511)]|perm[j,1,(int)((x>>9)&511)]|
                    perm[j,2,(int)((x>>18)&511)]|perm[j,3,(int)((x>>27)&511)]|perm[j,4,(int)(x>>36)];
                if(reflections){
                    if(y<best)return true;
                }else{
                    for(ulong v=y;v!=0;v&=v-1)
                        if(Rotate(y,BitOperations.TrailingZeroCount(v))<best)return true;
                }
            }
            return false;
        }
        private bool Kernel(int block,Span<int> pts,Span<int> answer) {
            // Ten homogeneous rows. Normalize the weight at pts[0] to one.
            Span<int> rows=stackalloc int[110];
            for(int r=0;r<10;r++){
                var a=f.matrices[block][r];
                for(int j=0;j<10;j++)rows[r*11+j]=a[pts[j+1]];
                rows[r*11+10]=a[pts[0]];
            }
            for(int i=0;i<10;i++){
                int r=i;
                while(r<10&&rows[r*11+i]==0)r++;
                if(r==10)return false;
                for(int j=i;j<=10&&r!=i;j++){
                    int v=rows[r*11+j];rows[r*11+j]=rows[i*11+j];rows[i*11+j]=v;
                }
                var normal=f.mul[f.inv[rows[i*11+i]]];
                for(int j=i+1;j<=10;j++)rows[i*11+j]=normal[rows[i*11+j]];
                for(r=i+1;r<10;r++){
                    int fac=rows[r*11+i];if(fac==0)continue;
                    var tab=f.mul[fac];
                    for(int j=i+1;j<=10;j++)rows[r*11+j]^=tab[rows[i*11+j]];
                }
            }
            answer[0]=1;
            for(int i=9;i>=0;i--){
                int v=rows[i*11+10];
                for(int j=i+1;j<10;j++)v^=f.mul[rows[i*11+j]][answer[j+1]];
                answer[i+1]=v;
            }
            return true;
        }
        private bool Matches(int block,Span<int> pts,Span<int> v) {
            foreach(var row in f.matrices[block]){
                int a=0;for(int i=0;i<K;i++)a^=f.mul[row[pts[i]]][v[i]];
                if(a!=0)return false;
            }
            return true;
        }
        private bool FullRank(int block,Span<int> pt) {
            const int n=11, period=16383;
            Span<int> a=stackalloc int[n*n],lead=stackalloc int[n];
            var rows=f.off[block];var lg=f.logs;var ex=f.exp;
            for(int r=0;r<n;r++)for(int j=0;j<n;j++)a[r*n+j]=rows[r][pt[j]];
            for(int i=0;i<n;i++){
                int r=i;
                while(r<n && a[r*n+i]==0)r++;
                if(r==n)return false;
                if(r!=i)for(int j=i;j<n;j++){
                    int v=a[r*n+j];a[r*n+j]=a[i*n+j];a[i*n+j]=v;
                }
                int inv=period-lg[a[i*n+i]];
                for(int j=i+1;j<n;j++){
                    int v=a[i*n+j];
                    if(v==0)lead[j]=2*period;
                    else{int log=lg[v]+inv;lead[j]=log>=period?log-period:log;}
                }
                for(r=i+1;r<n;r++){
                    int value=a[r*n+i];
                    if(value==0)continue;
                    int log=lg[value];
                    for(int j=i+1;j<n;j++)a[r*n+j]^=ex[log+lead[j]];
                }
            }
            return true;
        }
        private void Try(ulong mask){
            necklaces++;
            ulong minimal=reflections?mask:Least(mask);
            if(Earlier(mask,minimal))return;
            representatives++;
            Span<int> pt=stackalloc int[K],b=stackalloc int[K],w=stackalloc int[K],v=stackalloc int[K];
            Span<int> ratio=stackalloc int[K],other=stackalloc int[K];
            int n=0;
            for(ulong t=minimal;t!=0;t&=t-1)pt[n++]=BitOperations.TrailingZeroCount(t);
            // A non-invariant field weight would have a nonzero order-three Fourier component.
            if(!FullRank(0,pt)){
                nontrivialSingular++;
                if(!FullRank(1,pt))bothNontrivial.Add(minimal);
            }
            if(n!=K||!Kernel(0,pt,b))throw new Exception("Vandermonde kernel missing");
            if(Kernel(1,pt,v)){
                uint candidates=(1u<<f.sigmas.Length)-1;
                for(int i=0;i<K;i++){
                    ratio[i]=cube[f.mul[v[i]][f.inv[b[i]]]];
                    candidates&=compat[f.mul[ratio[i]][f.inv[f.mul[b[i]][b[i]]]]];
                    if(candidates==0)return;
                }
                for(uint t=candidates;t!=0;t&=t-1){
                    int s=f.sigmas[BitOperations.TrailingZeroCount(t)];
                    for(int i=0;i<K;i++)other[i]=f.mul[b[i]][f.mul[s][ratio[i]]^f.mul[b[i]][b[i]]];
                    if(Matches(2,pt,other)){survivors.Add(minimal);return;}
                }
            }else{
                firstSingular++;
                if(!Kernel(2,pt,w)){singular.Add(minimal);return;}
                foreach(int s in f.sigmas){
                    bool ok=true;
                    for(int i=0;i<K;i++){
                        int b2=f.mul[b[i]][b[i]];
                        int a3=f.mul[f.mul[s^1][w[i]]][f.inv[b[i]]]^b2;
                        if(!valid[f.mul[a3][f.inv[b2]]]){ok=false;break;}
                        other[i]=f.mul[root[a3]][b[i]];
                    }
                    if(ok&&Matches(1,pt,other)){survivors.Add(minimal);return;}
                }
            }
        }
        private void Necklaces(int t,int period,int remaining){
            if(t>K){
                if(remaining==0&&period==K){
                    ulong x=1;int at=0;
                    for(int i=1;i<K;i++){at+=gap[i];x|=1ul<<at;}
                    Try(x);
                }
                return;
            }
            int old=gap[t-period],low=Math.Max(1,remaining-(K-t)*gap[1]);
            int high=Math.Min(old,remaining-(K-t));
            for(int d=high;d>=low;d--){gap[t]=d;Necklaces(t+1,d==old?period:t,remaining-d);}
        }
        public string Run(int first,int last){
            if(reflections){
                for(uint a=31;a<(1u<<21);){
                    ulong x=1;
                    for(uint v=a;v!=0;v&=v-1){int j=1+BitOperations.TrailingZeroCount(v);x|=(1ul<<j)|(1ul<<(N-j));}
                    Try(x);
                    uint low=a&(~a+1),hi=a+low;a=hi|((a^hi)/low>>2);
                }
            }else{
                for(int d=first;d<=last;d++){gap[1]=d;Necklaces(2,1,N-d);}
            }
            return JsonSerializer.Serialize(new {first,last,reflections,necklaces,representatives,firstSingular,nontrivialSingular,bothNontrivial,singular,survivors});
        }
    }
    public static string Scan(string json,bool reflections,int first,int last){
        return new Search(JsonSerializer.Deserialize<Input>(json),reflections).Run(first,last);
    }
}
