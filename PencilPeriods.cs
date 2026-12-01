// Test the two-bit field moments for every direction pencil with a four-element period.
using System;
using System.Collections.Generic;
using System.Numerics;
using System.Text.Json;

public static class PencilPeriods
{
    public sealed class Input
    {
        public int[] U {get;set;}
        public int[] reps {get;set;}
        public int[][][] matrices {get;set;}
        public int[] sigmas {get;set;}
        public int[][] mul {get;set;}
        public int[] inv {get;set;}
    }

    private sealed class Search
    {
        private readonly Input input;
        private readonly int[][] mul;
        private readonly int[] cube=new int[128], root=new int[128];
        private readonly uint[] compatible=new uint[128];
        private readonly uint all;
        private readonly List<uint> singular=new List<uint>(),survivors=new List<uint>();
        private int pencils,secondSingular,rejectedShapes;

        public Search(Input input)
        {
            this.input=input;mul=input.mul;
            all=(1u<<input.sigmas.Length)-1;
            var known=new HashSet<int>(input.sigmas);
            for(int x=0;x<128;x++){
                cube[x]=mul[mul[x][x]][x];root[cube[x]]=x;
                for(int k=0;k<input.sigmas.Length;k++)
                    if(known.Contains(mul[input.sigmas[k]][x]))compatible[x]|=1u<<k;
            }
        }
        private static uint Translate(uint mask,int v)
        {
            if((v&1)!=0)mask=((mask&0x55555555u)<<1)|((mask>>1)&0x55555555u);
            if((v&2)!=0)mask=((mask&0x33333333u)<<2)|((mask>>2)&0x33333333u);
            if((v&4)!=0)mask=((mask&0x0f0f0f0fu)<<4)|((mask>>4)&0x0f0f0f0fu);
            if((v&8)!=0)mask=((mask&0x00ff00ffu)<<8)|((mask>>8)&0x00ff00ffu);
            if((v&16)!=0)mask=BitOperations.RotateLeft(mask,16);
            return mask;
        }
        private bool Solve(int block,Span<int> points,Span<int> answer)
        {
            Span<int> rows=stackalloc int[72];
            for(int r=0;r<8;r++){
                var source=input.matrices[block][r];
                for(int i=0;i<8;i++)rows[9*r+i]=source[points[i]];
                rows[9*r+8]=r==7?1:0;
            }
            for(int i=0;i<8;i++){
                int r=i;
                while(r<8&&rows[9*r+i]==0)r++;
                if(r==8)return false;
                if(r!=i){
                    for(int j=i;j<=8;j++){
                        int t=rows[9*r+j];rows[9*r+j]=rows[9*i+j];rows[9*i+j]=t;
                    }
                }
                var normalize=mul[input.inv[rows[9*i+i]]];
                for(int j=i+1;j<=8;j++)rows[9*i+j]=normalize[rows[9*i+j]];
                for(r=i+1;r<8;r++){
                    int factor=rows[9*r+i];
                    if(factor==0)continue;
                    var table=mul[factor];
                    for(int j=i+1;j<=8;j++)rows[9*r+j]^=table[rows[9*i+j]];
                }
            }
            for(int r=7;r>=0;r--){
                int v=rows[9*r+8];
                for(int j=r+1;j<8;j++)v^=mul[rows[9*r+j]][answer[j]];
                answer[r]=v;
            }
            return true;
        }
        private bool Check(int block,Span<int> points,Span<int> values,int goal)
        {
            for(int r=0;r<8;r++){
                var coeffs=input.matrices[block][r];
                int total=0;
                for(int i=0;i<8;i++)total^=mul[coeffs[points[i]]][values[i]];
                if(total!=(r==7?goal:0))return false;
            }
            return true;
        }
        private void Try(uint mask)
        {
            Span<int> points=stackalloc int[8];
            int n=0;
            for(uint left=mask;left!=0;left&=left-1){
                int t=BitOperations.TrailingZeroCount(left);
                if(t!=0 && Translate(mask,t)<=mask)return; // smaller translate or additional period
                points[n++]=t;
            }
            pencils++;
            Span<int> b=stackalloc int[8], v=stackalloc int[8], w=stackalloc int[8];
            Span<int> ratio=stackalloc int[8], other=stackalloc int[8];
            if(!Solve(0,points,b))throw new InvalidOperationException("Vandermonde weights are singular");
            uint possible=all;
            if(Solve(1,points,v)){
                for(int i=0;i<8;i++){
                    if(b[i]==0)throw new InvalidOperationException("zero Vandermonde residue");
                    ratio[i]=cube[mul[v[i]][input.inv[b[i]]]];
                    possible &= compatible[mul[ratio[i]][input.inv[mul[b[i]][b[i]]]]];
                    if(possible==0){rejectedShapes++;return;}
                }
                for(uint left=possible;left!=0;left&=left-1){
                    int s=input.sigmas[BitOperations.TrailingZeroCount(left)];
                    for(int i=0;i<8;i++)
                        other[i]=mul[b[i]][mul[s][ratio[i]]^mul[b[i]][b[i]]];
                    if(Check(2,points,other,s^1)){survivors.Add(mask);return;}
                }
            }else{
                secondSingular++;
                if(!Solve(2,points,w)){singular.Add(mask);return;}
                foreach(int s in input.sigmas){
                    bool ok=true;
                    for(int i=0;i<8;i++){
                        int a3=mul[mul[s^1][w[i]]][input.inv[b[i]]]^mul[b[i]][b[i]];
                        int shape=mul[a3][input.inv[mul[b[i]][b[i]]]];
                        if(Array.IndexOf(input.sigmas,shape)<0){ok=false;break;}
                        other[i]=mul[root[a3]][b[i]];
                    }
                    if(ok&&Check(1,points,other,root[s])){survivors.Add(mask);return;}
                }
            }
        }
        public string Run()
        {
            // The quotient has 32 cosets. Include zero by translation and select seven more.
            uint s=(1u<<7)-1;
            while(s<(1u<<31)){
                Try(1u|(s<<1));
                uint low=s&(~s+1),hi=s+low;
                s=hi|((s^hi)/low>>2);
            }
            return JsonSerializer.Serialize(new {input.U,pencils,secondSingular,rejectedShapes,singular,survivors});
        }
    }
    public static string Scan(string input)=>new Search(JsonSerializer.Deserialize<Input>(input)).Run();
}
