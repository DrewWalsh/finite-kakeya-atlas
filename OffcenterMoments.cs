using System;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Collections.Generic;

public sealed class OffcenterMoments
{
    public sealed class Data {
        public int[] columns {get;set;} public int[][] multiply {get;set;} public int[] inverse {get;set;}
        public int[][] gen {get;set;} public Trial[] cases {get;set;}
    }
    public sealed class Trial { public int[] slopes {get;set;} public int[] @base {get;set;} }
    private readonly Data data;
    private readonly int[] masks={7,11,13,19,21};
    private readonly int[,,] slope = new int[5,128,64];
    private readonly int[,] powers = new int[128,128];
    private readonly (int,int)[] pairs;
    private readonly int width;
    private OffcenterMoments(Data d) {
        data=d; var bits=new List<(int,int)>();
        for(int j=0;j<6;j++)for(int k=j+1;k<6;k++)bits.Add((j,k));
        pairs=bits.ToArray();width=5*64*7+pairs.Length*8;
        for(int a=0;a<128;a++){
            powers[a,0]=1;
            for(int e=1;e<128;e++)powers[a,e]=data.multiply[powers[a,e-1]][a];
        }
        for(int s=0;s<5;s++)for(int a=1;a<128;a++)for(int v=0;v<64;v++){
            int e=masks[s]; slope[s,a,v]=data.multiply[powers[d.inverse[a],e]][powers[v*2,e]^powers[v*2+1,e]];
        }
    }
    private byte[] Pack(int[] values) {
        var bytes=new byte[(width+7)/8]; int at=0;
        for(int i=0;i<values.Length;i++){
            int size=i<5*64?7:8;
            for(int j=0;j<size;j++,at++)if((values[i]&(1<<j))!=0)bytes[at>>3]|=(byte)(1<<(at%8));
        }
        return bytes;
    }
    private byte[] Eval(int[] f){
        var result=new int[5*64+pairs.Length];
        for(int i=0;i<64;i++){
            for(int j=0;j<i;j++){
                int a=data.columns[i]^data.columns[j],v=f[i]^f[j];
                for(int s=0;s<5;s++){int z=slope[s,a,v];result[s*64+i]^=z;result[s*64+j]^=z;}
            }
            for(int j=0;j<pairs.Length;j++){
                var (p,q)=pairs[j];
                if(((f[i]>>p)&(f[i]>>q)&1)!=0)result[5*64+j]^=128|data.columns[i];
            }
        }
        return Pack(result);
    }
    private static int[] Add(int[] a,int[] b){
        var o=new int[64];for(int i=0;i<64;i++)o[i]=a[i]^b[i];return o;
    }
    private static byte[] Sum(params byte[][] words){
        var o=new byte[words[0].Length];
        foreach(var w in words)for(int i=0;i<o.Length;i++)o[i]^=w[i];return o;
    }
    private byte[] Target(Trial t){
        var values=new int[5*64+pairs.Length];
        for(int s=0;s<5;s++){
            int sum=0;foreach(int c in t.slopes)sum^=powers[c,masks[s]];
            for(int i=0;i<64;i++)values[s*64+i]=sum;
        }
        return Pack(values);
    }
    public static void Build(string input,string output){
        var data=JsonSerializer.Deserialize<Data>(File.ReadAllText(input));var scan=new OffcenterMoments(data);
        int n=data.gen.Length;var zero=scan.Eval(new int[64]);var single=data.gen.Select(scan.Eval).ToArray();
        using var f=new BinaryWriter(File.Create(output));f.Write(scan.width);f.Write(n);f.Write(data.cases.Length);
        for(int j=0;j<n;j++)for(int i=0;i<j;i++)
            f.Write(Sum(scan.Eval(Add(data.gen[j],data.gen[i])),single[i],single[j],zero));
        foreach(var t in data.cases){
            var baseValue=scan.Eval(t.@base);f.Write(Sum(baseValue,scan.Target(t)));
            for(int i=0;i<n;i++)f.Write(Sum(baseValue,scan.Eval(Add(t.@base,data.gen[i]))));
        }
    }
}
