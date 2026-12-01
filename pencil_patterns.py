"""Enumerate k-ray incidence types using sorted partition shapes and their stabilizers."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from five_patterns import partitions


def representatives(n, floor):
    vertices = tuple(range(n))
    pairs = tuple(combinations(vertices,2))
    indices = {e:i for i,e in enumerate(pairs)}
    perms = list(permutations(vertices))
    images = [[indices[tuple(sorted((perm[i],perm[j])))] for i,j in pairs] for perm in perms]
    options = []
    for ray in vertices:
        choices = []
        for cells in partitions([v for v in vertices if v!=ray]):
            edges = [indices[tuple(sorted(e))] for block in cells for e in combinations(block,2)]
            mask = sum(1<<j for j in edges)
            gain = n-1-len(cells)
            profile = (gain,tuple(sorted(map(len,cells),reverse=True)))
            choices.append((profile,mask,len(edges)-gain))
        options.append(sorted(choices,reverse=True))
    # Only masks belonging to one local partition ever require a change of labels.
    @lru_cache(maxsize=400000)
    def transformed(mask, perm_index):
        image = 0
        while mask:
            bit = mask & -mask
            image |= 1 << images[perm_index][bit.bit_length()-1]
            mask ^= bit
        return image

    @lru_cache(maxsize=None)
    def compatible_profiles(profiles):
        return [j for j,perm in enumerate(perms) if all(profiles[perm[r]]==profiles[r] for r in vertices)]

    shapes = sorted({profile for profile,_,_ in options[0]},reverse=True)
    edges = {profile: profile[0]+penalty for profile,_,penalty in options[0]}
    by_shape = [{shape:[mask for profile,mask,_ in opts if profile==shape] for shape in shapes}
                for opts in options]
    reps, masks = [], []

    def visit(ray, used, profiles, stabilizer, seen):
        if ray==n:
            key=tuple(masks)
            if key in seen:
                return
            for j in compatible_profiles(profiles):
                image=[0]*n
                for r,mask in enumerate(masks):
                    image[perms[j][r]]=transformed(mask,j)
                seen.add(tuple(image))
            colors=[-1]*len(pairs)
            for r,mask in enumerate(masks):
                while mask:
                    bit=mask & -mask
                    colors[bit.bit_length()-1]=r
                    mask^=bit
            reps.append(colors)
            return
        fixed=[j for j in stabilizer if perms[j][ray]==ray]
        visited=set()
        for mask in by_shape[ray][profiles[ray]]:
            if used&mask or mask in visited:
                continue
            child=[]
            for j in fixed:
                other=transformed(mask,j)
                visited.add(other)
                if other==mask:
                    child.append(j)
            masks.append(mask)
            visit(ray+1,used|mask,profiles,child,seen)
            masks.pop()
    for profiles in combinations_with_replacement(shapes,n):
        if sum(s[0] for s in profiles)>=floor and sum(edges[s] for s in profiles)<=len(pairs):
            visit(0,0,profiles,compatible_profiles(profiles),set())
    return reps


if __name__=='__main__':
    import argparse,json
    from pathlib import Path
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('number',type=int)
    parser.add_argument('minimum',type=int)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    rows=representatives(args.number,args.minimum)
    args.output.write_text(json.dumps(rows,separators=(',',':'))+'\n',encoding='utf-8',newline='\n')
    print(len(rows),'incidence types')
