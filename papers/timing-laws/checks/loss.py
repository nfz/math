"""Independent full-history terminal test and permutation count.

All choices and outcomes use integers. In the tree the only pruned branches
are those whose terminal event is already impossible. Scores are counts of
successful histories out of M**n, maximized before each fresh symbol.
"""
from collections import Counter
from functools import lru_cache
from itertools import product, permutations


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def missing(s,t,perms):
    return min(len({i for j,d in enumerate(s) for i in range(d)
                    if p[i] >= t[p[j]]}) for p in perms)


def compile_event(s,M):
    # Each bit denotes a possible successful terminal word in source labels.
    # Ignore predictions outside the requested prefix, which never affect
    # success. Tagging a label twice is pruned, as success needs n distinct.
    n = len(s)
    words = tuple(product(range(M),repeat=n))
    symbols = []
    guesses = []
    for label,depth in enumerate(s):
        symbols.append(tuple(sum(1 << a for a,w in enumerate(words)
                                 if w[label] == v) for v in range(M)))
        guesses.append(tuple(sum(1 << a for a,w in enumerate(words)
                                 if w[:depth] == prefix)
                             for prefix in product(range(M), repeat=depth)))
    return (1 << len(words))-1, tuple(symbols), tuple(guesses)


def optimum(t,event):
    all_words, symbols, guesses = event
    n = len(t)
    timeline = []
    for epoch in range(n):
        timeline.extend((True,j) for j,a in enumerate(t) if a == epoch)
        timeline.append((False,epoch))

    @lru_cache(None)
    def visit(index,tags,possible):
        if not possible:
            return 0
        if index == len(timeline):
            require(possible & (possible-1) == 0, "ambiguous terminal")
            return 1
        assigning,pos = timeline[index]
        if assigning:
            best = 0
            for label in range(n):
                if label in tags:
                    continue
                after = tags[:pos]+(label,)+tags[pos+1:]
                for filter_mask in guesses[label]:
                    allowed = possible & filter_mask
                    if allowed:
                        best = max(best, visit(index+1,after,allowed))
            return best
        require(tags[pos] != -1, "output without an action")
        return sum(visit(index+1,tags,possible & mask)
                   for mask in symbols[tags[pos]])

    score = visit(0,(-1,)*n,all_words)
    visit.cache_clear()
    return score


def test(n,M):
    schedules = list(product(*(range(i+1) for i in range(n))))
    perms = tuple(permutations(range(n)))
    counts = Counter()
    table = {}
    for s in schedules:
        event = compile_event(s,M)
        for t in schedules:
            k = missing(s,t,perms)
            score = optimum(t,event)
            require(score == M**(n-k), ("adaptive vs permutation",M,s,t,k,score))
            if M == 2 and s == (0,1,2,3) and t == (0,0,1,2):
                require(score == 4, "full-history example")
            table[s,t] = k
            counts[k] += 1
    for s in schedules:
        for t in schedules:
            for u in schedules:
                require(table[s,u] <= table[s,t]+table[t,u], "triangle")
    sequential = tuple(range(n))
    for t in schedules:
        heights = []
        for h in t:
            heights.append(1+max(heights[:h],default=0))
        require(table[sequential,t] == n-max(heights), "chain identity")
    delayed = tuple(max(0,j-1) for j in range(n))
    require(table[sequential,delayed] == n//2, "one-step delay")
    print("M=%d n=%d pairs=%d denominator=%d k histogram=%s" %
          (M,n,len(table),M**n,sorted(counts.items())))


if __name__ == "__main__":
    for alphabet,maximum in ((2,4),(3,3)):
        for size in range(1,maximum+1):
            test(size,alphabet)
    print("PASS optimum of adaptive full-history event")
