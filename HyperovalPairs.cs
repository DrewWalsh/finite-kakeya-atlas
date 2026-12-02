using System;
using System.IO;
using System.Numerics;
using System.Text.Json;
using System.Collections.Generic;

// Moment images are columns. The gauge and maximum overlaps are counted in the actual plane.
public sealed class HyperovalPairs
{
    const int Q = 128, Rays = 65, Words = 11;
    readonly int[,] product = new int[Q,Q];
    readonly int[,] powers = new int[Q,Q];
    readonly ulong[][] images = new ulong[129 * Q * 6][];

    public HyperovalPairs()
    {
        for (int a=0; a<Q; a++)
            for (int b=0; b<Q; b++)
            {
                int x=a, y=b, answer=0;
                while (y!=0)
                {
                    if ((y & 1)!=0) answer ^= x;
                    y >>= 1;
                    x <<= 1;
                    if ((x & Q)!=0) x ^= 193;
                }
                product[a,b]=answer;
            }
        for (int a=0; a<Q; a++)
        {
            powers[a,0]=1;
            for (int i=1; i<Q; i++) powers[a,i]=product[a,powers[a,i-1]];
        }
    }

    ulong[] Image(int ray, int difference, int coordinate)
    {
        int index=(ray*Q+difference)*6+coordinate;
        if (images[index]!=null) return images[index];
        var result=new ulong[Words];
        int bit=0;
        for (int gap=1; gap<=3; gap++)
        {
            int power=1<<gap, j=1+power, cap=127-j, z=2<<coordinate;
            int value=product[powers[difference,j], z^powers[z,power]];
            for (int i=0; i<=cap; i++)
            {
                if ((i & j)!=0) continue;
                int coefficient=ray==Q ? (i==cap ? 1 : 0) : powers[ray,i];
                ulong y=(ulong)product[value,coefficient];
                result[bit>>6] |= y << (bit & 63);
                if ((bit & 63)>57) result[(bit>>6)+1] |= y >> (64-(bit & 63));
                bit+=7;
            }
        }
        if (bit!=672) throw new InvalidDataException("Wrong number of binary moments");
        images[index]=result;
        return result;
    }

    int Rank(byte[] input, int offset)
    {
        var pivots=new ulong[672][];
        var row=new ulong[Words];
        int rank=0;
        for (int i=0; i<Rays; i++)
        for (int bit=0; bit<6; bit++)
        {
            Image(input[offset+i],input[offset+Rays+i],bit).CopyTo(row,0);
            for (int w=Words-1; w>=0; w--)
            {
                while (row[w]!=0)
                {
                    int j=64*w+BitOperations.Log2(row[w]);
                    var pivot=pivots[j];
                    if (pivot==null)
                    {
                        pivots[j]=(ulong[])row.Clone();
                        rank++;
                        goto NextColumn;
                    }
                    for (int k=0; k<=w; k++) row[k]^=pivot[k];
                }
            }
            NextColumn:;
        }
        return rank;
    }

    (int fixedShears, int maximum) Intersections(byte[] input, int start)
    {
        int fixedShears=0, maximum=0;
        var counts=new int[Q];
        for (int m=0; m<Q; m++)
        {
            Array.Clear(counts,0,Q);
            int infinity=0;
            for (int j=0; j<Rays; j++)
            {
                int ray=input[start+j], d=input[start+Rays+j];
                if (ray==Q)
                {
                    infinity=(m==0 || m==d) ? 1 : 0;
                    continue;
                }
                int b=product[m,ray];
                counts[b]++; counts[b^d]++;
            }
            for (int b=0; b<Q; b++)
            {
                int overlap=2*(counts[b]+infinity);
                if (overlap==130) fixedShears++;
                else maximum=Math.Max(maximum,overlap);
            }
        }
        return (fixedShears,maximum);
    }

    public void Run(string inputPath, string outputPath)
    {
        byte[] bytes=File.ReadAllBytes(inputPath);
        if (bytes.Length%(2*Rays)!=0) throw new InvalidDataException("Incomplete projection");
        var result=new List<int[]>();
        for (int offset=0; offset<bytes.Length; offset+=2*Rays)
        {
            var (fixedShears,maximum)=Intersections(bytes,offset);
            result.Add(new int[]{ Rank(bytes,offset),fixedShears,maximum });
        }
        File.WriteAllText(outputPath,JsonSerializer.Serialize(result));
        Console.WriteLine("{0}: {1} marked projections",Path.GetFileNameWithoutExtension(inputPath),result.Count);
    }
}
