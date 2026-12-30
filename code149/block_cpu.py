"""Exact independent CPU check. Group identical local supports, then join their partitions."""
from itertools import permutations, product
from collections import Counter
from pathlib import Path
from math import prod

def pattern(perm, phase):
    # A sum of fourth roots vanishes when opposite counts agree.
    support = []
    for k, t in product(range(4),repeat=2):
        exps = Counter((k*perm[a] + 2*((a&t).bit_count()) + phase*(a>>1))%4 for a in range(4))
        if exps[0]!=exps[2] or exps[1]!=exps[3]:
            support.append((k,t))
    return tuple(support)

def main():
    table = Counter(pattern(p,c) for p in permutations(range(4)) for c in (0,1))
    hist=Counter()
    for four in product(table, repeat=4):
        adj = [set() for _ in range(16)]
        for i,block in enumerate(four):
            for k,t in block:
                a,b=4*k+i,4*i+t
                adj[a].add(b)
                adj[b].add(a)
        todo=set(range(16))
        s=f=0
        while todo:
            start=todo.pop()
            cc={start}
            stack=[start]
            while stack:
                j=stack.pop()
                for b in adj[j]&todo:
                    todo.remove(b)
                    cc.add(b)
                    stack.append(b)
            s+=1
            f+=all(x%4 and x//4 for x in cc)
        hist[s,f]+=prod(table[x] for x in four)
    print('distinct local supports',len(table),'weighted cases',sum(hist.values()))
    print('all dephased multiplicity')
    for (s,f),v in sorted(hist.items()):
        print(s,f,v)
    expected = Path(__file__).with_name('cuda_run.txt').read_text().splitlines()[2:]
    assert sum(hist.values())==48**4
    assert sorted((a,b,c) for (a,b),c in hist.items())==[tuple(map(int,l.split())) for l in expected]
    print('Independent histogram agrees with CUDA.')
if __name__=='__main__': main()
