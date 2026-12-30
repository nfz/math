# Quantitative specialization in Section 10. Adapted from the shorter
# manuscript. Updated repetition count and product-loss estimate.
from collections import Counter
from itertools import combinations, product
import json


def need(test, *details):
    if not test:
        raise ArithmeticError(details)


def rank(rows):
    """Rank over F_2. Each integer encodes one row."""
    basis = {}
    for v in rows:
        while v:
            j = v.bit_length()
            if j not in basis:
                basis[j] = v
                break
            v ^= basis[j]
    return len(basis)


def subspaces(n):
    for dim in range(n+1):
        for js in combinations(range(n), dim):
            choices = [(i, j) for i, a in enumerate(js)
                       for j in range(a+1, n) if j not in js]
            for bits in range(1 << len(choices)):
                basis = [1 << j for j in js]
                for i, (a, j) in enumerate(choices):
                    if bits & (1 << i):
                        basis[a] |= 1 << j
                yield basis


def block(w):
    """Support (variable, row, column) of the grouped construction."""
    s, r, p, q = 4*w, 3*w, 5*w, 40*w-36
    terms = [(i, r+i % (2*w), i) for i in range(s)]
    terms.extend((s+j, i, i+j) for i in range(r) for j in range(w))
    for row_group, x_group, i, j in product(range(3), range(4), range(w), range(w)):
        c = s + (4*row_group+x_group)*(3*w-3)
        c += i if i == j else w+i+j-1
        terms.append((w*x_group+j, row_group*w+i, c))
    dims = p, p, q
    need(len(terms) == len(set(terms)) == 4*w+15*w*w, 'binary')
    for axis in range(3):
        a, b = (axis+1) % 3, (axis+2) % 3
        flat = [0]*dims[axis]
        for t in terms:
            need(0 <= t[axis] < dims[axis], 'support')
            flat[t[axis]] ^= 1 << (t[a]*dims[b]+t[b])
        need(rank(flat) == dims[axis], 'flattening', w, axis)
    return terms


def binary_contraction(terms, m, p):
    out = [0]*p
    for x, row, col in terms:
        if m & (1 << x):
            out[row] ^= 1 << col
    return out


def check_block(w):
    terms = block(w)
    p, s, q = 5*w, 4*w, 40*w-36
    half = (1 << (2*w))-1
    def contract(mask):
        return binary_contraction(terms, mask, p)
    need(rank(contract(half)+contract(half << (2*w))) == 2*p,
         'row-contraction supports not disjoint')
    # Check every column lies in exactly one group with y set to zero.
    groups = [set() for j in range(q)]
    for x, row, col in terms:
        if x < s:
            groups[col].add(row//w)
    need(all(len(g) == 1 for g in groups), 'nonunique row group')
    for omit in range(5):
        bottom = [i for i in (0, 1) if 3+i != omit]
        top = [i for i in range(3) if i != omit]
        left = [j for j in range(4) if j not in bottom]
        chosen = [(i*w+j, (3+i)*w+j, i*w+j) for i in bottom for j in range(w)]
        for g, ix in zip(top, left):
            for j in range(w):
                chosen.append((ix*w+j, g*w+j, s+(4*g+ix)*(3*w-3)+j))
        cols = {t[2] for t in chosen}
        actual = [t for t in terms if t[0] < s and t[2] in cols]
        need(sorted(actual) == sorted(chosen), 'unwanted product')
        need(all(len({v[a] for v in chosen}) == s for a in range(3)), 'diagonal')
        need(all(v[1]//w != omit for v in chosen), 'omitted rows')
    # Enumerate all small masks. Larger blocks get all pairs, all pure y
    # contractions, the two specializations above and the all-ones vector.
    if w <= 3:
        masks = range(1 << p)
    else:
        masks = {0, (1 << p)-1}
        masks.update(1 << j for j in range(p))
        masks.update((1 << i)+(1 << j) for i, j in combinations(range(p), 2))
        masks.update(m << s for m in range(1 << w))
    for v in masks:
        e = bin((v | (v >> (2*w))) & half).count('1')
        need(rank(contract(v)) == (3*w+e if v else 0), 'contraction', w, v)
    bad = [t for t in terms if t[2] < s or (t[2]-s) % (3*w-3) < w]
    need(rank(binary_contraction(bad, 1, p)) < 3*w+1, 'missing negative control')
    return dict(w=w, shape=[p,p,q], ones=len(terms), masks=len(masks),
                all_binary_masks=(w <= 3), omitted_group_choices=5)


def check_matching():
    # Two singleton labels and one extra 2 by 2 identity in the complement.
    def pair(a, c):
        return sum(c << (4*i) for i in range(4) if a & (1 << i))
    diagonal = [pair(1,1), pair(2,2)]
    extra = pair(4,4) ^ pair(8,8)
    def deficits(vs):
        h = rank(vs+diagonal+[extra])-3
        j = rank(vs+diagonal)-2
        return h, j
    tested = sharp = 0
    for c, d in product(range(1,16), repeat=2):
        if c == d:
            continue
        for a, b in product(range(1,16), repeat=2):
            vs = [pair(a, c), pair(b, d)]
            h, j = deficits(vs)
            need(j <= 2*h, 'projection estimate')
            need(sum(v not in diagonal for v in vs) <= 4*h, 'off-diagonal count')
            tested += 1
            sharp += int(j == 2*h and h > 0)
    need(sharp > 0, 'support estimate never tight')
    extra = pair(4,4)
    need(deficits([extra]) == (0,1), 'rank-one counterexample')
    # The same obstruction is covered by the defect version of the support estimate.
    corrected = 0
    for a,b,c,d in product(range(1,16), repeat=4):
        if c != d:
            loss, outside = deficits([pair(a,c),pair(b,d)])
            need(outside <= 2*loss+1, 'defect correction',a,b,c,d)
            corrected += 1
    return dict(product_pairs=tested, nonzero_tight=sharp, rank_one_failure=True,
                defect_one_pairs=corrected)


def check_pivots():
    # Arbitrary kernels crossing all five groups in a seven-coordinate model.
    labels = [0,1,2,3,4,0,3]
    masks = [sum(1 << j for j,t in enumerate(labels) if t == i) for i in range(5)]
    checked = mixed = 0
    for K in subspaces(len(labels)):
        losses = [len(K)-rank(v & mask for v in K) for mask in masks]
        need(sum(losses) <= 4*len(K), 'average kernel loss')
        checked += 1
        mixed += int(sum(losses) < 4*len(K))
    return dict(kernels=checked, strict=mixed)


def active_info(L):
    """w=4. T(2,1) + T(1,0), three private y's then one shared y."""
    s = 16
    mask = 0
    for v in L:
        mask |= v
    active = [bool(mask & (1 << j)) for j in (48,49,50)]
    if mask >> 51:
        active[0] = active[1] = True
    K = sum(active)
    U = K+int(active[0] and active[1])
    active_mask = (1 << 51) if active[0] and active[1] else 0
    for i, on in enumerate(active):
        if on:
            active_mask |= (65535 << (s*i)) | (1 << (48+i))
    eta = s*K+U-rank(v & active_mask for v in L)
    return mask, active, K, U, eta, active_mask


def check_first_quotients():
    w, s, p = 4, 16, 20
    terms = block(w)
    bases = [
        [1 << i for i in (0,8,16,48,49,50,51)],
        [sum(1 << i for i in range(48) if i % 3 == j) for j in range(3)]
        + [(1 << (48+i)) | (1 << (4+10*i)) for i in range(4)]]
    local = {}
    total = graphs = partial = max_eta = 0
    for small in subspaces(7):
        for template in bases:
            L = [apply_map(v,template) for v in small]
            need(rank(L) == len(L), 'template dependence')
            mask, act, K, U, eta, active_mask = active_info(L)
            partial += int(act[0] != act[1])
            max_eta = max(max_eta,eta)
            t = generic = 0
            for i in range(3):
                xmask = (mask >> (i*s)) & 65535
                t += int(not act[i] and xmask != 0)
                a = xmask | (((mask >> (48+i)) & 1) << s)
                if i < 2:
                    a |= (mask >> 51) << (s+1)
                # At a formal generic point the nonvanishing pattern is the
                # union of the supports. Check the actual block at this pattern.
                if a not in local:
                    local[a] = rank(binary_contraction(terms,a,p))
                generic += local[a]
            need(s*K+U-eta <= len(L) <= s*K+U+s*t, 'dimension')
            need(2*generic >= 2*(len(L)-U+w*K+w*t)+eta, 'generic inequality')
            graph = rank(v & ((1 << 48)-1) for v in L) == len(L)
            graphs += int(graph and U > 0)
            image = [v & active_mask for v in L]
            clean, _ = split_basis(image,15 << 48)
            need(rank(clean) >= s*K-eta, 'clean projection')
            total += 1
    # Three y-only blocks at a,b,a+b over F_2.
    largest = max(3*w*(a+b+(a^b)) for a,b in product((0,1), repeat=2))
    need(largest == 24 and largest < 9*w, 'generic point control')
    need(0 < partial < total, 'partial coverage')
    return dict(subspaces=total, active_graphs=graphs, largest_defect=max_eta,
                partially_active_items=partial, binary_specialization=largest, formal_rank=9*w)


def positions(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits -= low


def split_basis(rows, mask):
    """Separate the intersection with ker(mask) and lift an image basis."""
    pivots, null = {}, []
    for v in rows:
        while v & mask:
            j = (v & mask).bit_length()-1
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
        else:
            if v:
                null.append(v)
    return null, sorted(pivots.items())


def reduced_basis(rows):
    pivots = {}
    for v in rows:
        for j, a in pivots.items():
            if v & (1 << j):
                v ^= a
        if v:
            i = v.bit_length()-1
            for j, a in pivots.items():
                if a & (1 << i):
                    pivots[j] ^= v
            pivots[i] = v
    return pivots


def apply_map(v, images):
    y = 0
    for i in positions(v):
        y ^= images[i]
    return y


def check_mixed_quotients():
    """Construct actual extractions factoring through three mixed quotients."""
    from random import Random
    rng = Random(3325741)
    w, s, p, q = 4, 16, 20, 124
    terms = []
    # T(2,1) and the filler T(1,0).
    for b in range(3):
        for x, r, c in block(w):
            if x == s:
                j = 3*s+b
            elif x == s+1 and b < 2:
                j = 3*s+3
            elif x < s:
                j = b*s+x
            else:
                continue
            terms.append((j, b*p+r, b*q+c))
    rows, cols = [0]*5, [0]*5
    for j, r, c in terms:
        if j < 3*s:
            group = (r % p)//w
            rows[group] |= 1 << r
            cols[group] |= 1 << c
    for groups, d in ((rows, 3*p), (cols, 3*q)):
        need(sum(groups) == (1 << d)-1, 'partition')
        need(all(not (a & b) for a,b in combinations(groups,2)), 'overlap')

    def random_basis(n, m, style):
        vectors = []
        while len(vectors) < m:
            if style == 0:
                v = 1 << rng.randrange(n)
            elif style == 1:
                v = (1 << rng.randrange(n)) ^ (1 << rng.randrange(n))
            else:
                v = rng.getrandbits(n)
            if rank(vectors+[v]) > len(vectors):
                vectors.append(v)
        return vectors

    def factor_out(F, G, A, K, omit):
        # A,G remove each pivot output. F sends the corresponding pivot
        # to a linear combination of survivors. Only F can use omitted
        # inputs, so the additional images cause no cross terms.
        inside, lifts = split_basis(K, omit)
        pivots = reduced_basis([apply_map(v,F) for v in inside])
        delete = sum(1 << i for i in pivots)
        for j, z in enumerate(F):
            for i, v in pivots.items():
                if z & (1 << i):
                    F[j] ^= v
        for J in (G,A):
            for j in range(len(J)):
                J[j] &= ~delete
        for i, v in lifts:
            F[i] ^= apply_map(v,F)
        need(all(not apply_map(v,F) for v in K), 'quotient does not factor')
        return delete

    count = saved = mixed = active = partial = 0
    for test in range(108):
        ymask = (15,15,11,10,9,4,6,5,1,2,0,7)[test//9]
        ambient = [1 << j for j in positions(((1 << 48)-1)+(ymask << 48))]
        Z = random_basis(len(ambient),len(ambient)-test%9,0 if test%4 == 0 else 2)
        L = [apply_map(v,ambient) for v in Z]
        B = random_basis(3*p, 1+test % 7, (test//9) % 3)
        C = random_basis(3*q, 1+(3*test) % 8, (test//27) % 3)
        mixed += int(any(v >> p and v & ((1 << p)-1) for v in B) and
                     any(v >> q and v & ((1 << q)-1) for v in C))
        _, act, K, U, eta, _ = active_info(L)
        active += int(K == 3)
        partial += int(act[0] != act[1])
        zero_y, _ = split_basis(L, 15 << 48)
        dual = reduced_basis(zero_y)
        d = len(dual)
        need(d >= len(L)-U, 'first loss')
        for use_rows in (True,False):
            K, groups = (B,rows) if use_rows else (C,cols)
            omit = max(range(5), key=lambda i: rank(v & groups[i] for v in K))
            # Map all first coordinates from an explicit basis in L.
            A = [sum(1 << i for i,v in enumerate(dual.values()) if v & (1 << j))
                 for j in range(3*s+4)]
            F, G = [0]*(3*p), [0]*(3*q)
            bottom = [i for i in (0,1) if i+3 != omit]
            top = [i for i in range(3) if i != omit]
            assign = dict(zip([i for i in range(4) if i not in bottom],top))
            for i, j in enumerate(dual):
                b, x = divmod(j,s)
                group, a = divmod(x,w)
                if group in bottom:
                    row, col = (3+group)*w+a, x
                else:
                    z = assign[group]
                    row, col = z*w+a, s+(4*z+group)*(3*w-3)+a
                F[b*p+row] = G[b*q+col] = 1 << i
            if use_rows:
                deleted = factor_out(F,G,A,B,rows[omit])
                deleted |= factor_out(G,F,A,C,0)
            else:
                deleted = factor_out(G,F,A,C,cols[omit])
                deleted |= factor_out(F,G,A,B,0)
            need(not any(apply_map(v,F) for v in B), 'row kernel')
            need(not any(apply_map(v,G) for v in C), 'column kernel')
            survivors = [i for i in range(d) if not (deleted & (1 << i))]
            first = [sum(1 << j for j,z in enumerate(A) if z & (1 << i))
                     for i in survivors]
            need(rank(first+L) == len(L), 'first covector outside L')
            actual = Counter()
            for j,r,c in terms:
                for i in positions(A[j]):
                    for l in positions(F[r]):
                        actual[i,l] ^= G[c]
            need({t:v for t,v in actual.items() if v} ==
                 {(i,i):1 << i for i in survivors}, 'mixed products', test)
            baseline = len(L)-U-len(B)-len(C)
            need(5*(len(survivors)-baseline) >= len(K), 'insufficient saving')
            saved += len(survivors)-baseline
            count += 1
    need(mixed and partial and 0 < active < count//2, 'coverage')
    return dict(instances=count//2, both_kernels_cross_blocks=mixed,
                all_blocks_active=active, partial=partial, exact_maps=count, total_saved=saved)


def check_polynomial_columns():
    """Direct F_2 rank of all pairs of subspaces for 2 <= w <= 5."""
    counts = []
    for w in (2,3,4,5):
        # Extract the first copy from the actual block and contract it.
        entries = [(i,r,c-4*w) for i,r,c in block(w)
                   if i < w and r < w and 4*w <= c < 7*w-3]
        need(len(entries) == w*w, 'C support')
        data = {}
        for a,b in product(range(1 << w),repeat=2):
            out = 0
            for i,r,c in entries:
                if (a >> i) & (b >> r) & 1:
                    out ^= 1 << c
            mul = 0
            for i in positions(a):
                mul ^= b << i
            recovered = (out >> w) << 1
            for i in positions(out & ((1 << w)-1)):
                recovered ^= 1 << (2*i)
            need(mul == recovered, 'convolution', w,a,b)
            data[a,b] = out,mul
        spaces = list(subspaces(w))
        pairs = nontrivial = directions = tight = 0
        for U,V in product(spaces, repeat=2):
            pairs += 1
            codim = 2*w-len(U)-len(V)
            cols = [data[u,v] for u in U for v in V]
            full = rank(a for a,b in cols)
            normal = rank(b for a,b in cols)
            need(full >= 3*w-3-3*codim, 'column deficiency',w,U,V)
            if codim < w-1:
                need(normal >= 2*w-1-codim, 'product dimension',w,U,V)
                need(full-normal >= w-2-2*codim, 'shift argument',w,U,V)
                nontrivial += 1
                directions += int(full > normal)
                tight += int(codim > 0 and full == 3*w-3-3*codim)
        need(w==2 or directions, 'diagonal component missing',w)
        counts.append(dict(w=w, all_pairs=pairs, positive_bounds=nontrivial,
                           beyond_multiplication=directions, nonzero_tight=tight))
    return counts


def check_mixed_columns():
    """Direct column flattening on three blocks with mixed linear constraints."""
    from random import Random
    rng = Random(381)
    w,s,p,q,K = 4,16,20,124,3
    terms = [(b*s+j,b*p+r,b*q+c) for b in range(K) for j,r,c in block(w) if j<s]
    # Generate quotient columns from independent, mixed kernel relations.
    def matrix(n,codim,mode):
        J = rng.sample(range(n),codim)
        pivots = set(J)
        fixed = ((1 << n)-1) ^ sum(1 << j for j in J)
        images = [1 << j for j in range(n)]
        for j in pivots:
            if mode == 0:
                images[j] = 0
            elif mode == 1:
                images[j] = fixed & (1 << ((j+n//3)%n))
            else:
                images[j] = fixed & rng.getrandbits(n)
        need(rank(images) == n-codim, 'constraint dimension')
        return images
    tested = nonzero = maxloss = 0
    for a,b,mode in product(range(5),range(5),range(3)):
        X,R = matrix(s*K,a,mode),matrix(p*K,b,mode)
        flat = [0]*(q*K)
        for i,r,c in terms:
            for k in positions(X[i]):
                flat[c] ^= R[r] << (k*p*K)
        loss = q*K-rank(flat)
        need(loss <= 38*(a+b), 'mixed column rank', a,b,mode,loss)
        tested += 1
        nonzero += int(loss>0)
        maxloss = max(loss,maxloss)
    need(nonzero and maxloss, 'rank-loss coverage')
    return dict(cases=tested, nonzero_losses=nonzero, max_loss=maxloss)


def check_lift(h, k, profit, order, R=2):
    """Expand both cancellation maps over Z with smaller R than the converse."""
    w = 4*h
    s, p, q = 4*w, 5*w, 40*w-36
    a, b, c = (s+h)*k+profit, p*k, q*k
    N = R*(a+b+c)
    height = order-2
    data = block(w)
    # Build the actual item, including private and shared y variables.
    item = []
    for i in range(k):
        for v, row, col in data:
            if v < s:
                z = s*i+v
            elif v < s+h:
                z = s*k+h*i+v-s
            elif v < s+h+profit:
                z = (s+h)*k+v-s-h
            else:
                continue
            item.append((z, p*i+row, q*i+col))
    need(len({v for v,_,_ in item})==a, 'missing variable')
    need(len(set(item)) == len(item), 'shared y collisions')
    # X uses the diagonal lift of the third coordinate.
    embedded = set()
    for i, j, l in item:
        for da, db, dc in product(range(R), repeat=3):
            idx = (i*R+da, (a+j)*R+db) + ((a+b+l)*R+dc,)*height
            embedded.add(idx)
    need(len(embedded) == R**3*len(item), 'duplicate inserted monomial')
    need(all(len(set(t)) > 1 for t in embedded), 'overlap with unit')
    chosen = Counter({t:1 for t in embedded})
    for label in range(N):
        chosen[(label,)*order] += 1
    # Apply the maps on k lifted source blocks. The third part is split
    # before applying the maps and therefore contributes only R terms.
    for copy in range(k):
        for var, row, col in data:
            if var < s:
                start = R*(copy*s+var)
            elif var < s+h:
                start = R*(k*s+copy*h+var-s)
            elif var < s+h+profit:
                start = R*(a-profit+var-s-h)
            else:
                continue
            r0 = R*(a+p*copy+row)
            for nu in range(R):
                t = (R*(a+b+copy*q+col)+nu,)*height
                for z in range(start, start+R):
                    for j in range(r0,r0+R):
                        chosen[(z,j)+t] -= 1
    desired = Counter({(i,)*order:1 for i in range(N)})
    need({t:v for t,v in chosen.items() if v} == desired, 'cancellation failed')
    # Omitting a single source occurrence leaves an actual nonzero residual.
    altered = chosen.copy()
    altered[next(iter(embedded))] += 1
    need({t:v for t,v in altered.items() if v} != desired, 'altered source accepted')
    # Unselected items are eliminated by the pivot map on the first factor.
    pivots = set(range(0,a*R,R))
    plain = Counter()
    for i in range(N):
        if i not in pivots:
            plain[(i,)*order] += 1
    for t in embedded:
        if t[0] in pivots:
            for i in range(t[0]+1,t[0]+R):
                plain[(i,)+t[1:]] -= 1
        else:
            plain[t] += 1
    need({t:v for t,v in plain.items() if v} ==
         {(j,)*order:1 for j in range(N) if j not in pivots}, 'pivot')
    if height > 1:
        # Replacing the synchronized last sum by independent sums produces
        # cross terms, which would make the naive lift invalid.
        sample = min(embedded)
        bad = sample[:-1]+(sample[-1]+1,)
        need(bad not in embedded and bad not in desired, 'unsynchronized lift')
    return dict(w=w, k=k, h=h, profit=profit, d=order, reduced_R=R, selected=N, deleted=N-a,
                embedded_products=len(embedded), unsynchronized_rejected=(height>1))


def profits(items, L):
    table = [0]
    for i in range(1,L+1):
        choices = [table[i-k]+v for k,v in items if k <= i]
        table.append(max([table[-1]]+choices))
    return table


def packing_tests():
    ntable = valid = trials = bad = 0
    for a in product(range(7), repeat=5):
        g = (0,0)+a
        ntable += 1
        if any(g[i]+g[j]>g[i+j] for i in range(1,7) for j in range(1,7-i)):
            continue
        valid += 1
        items = [(j,z) for j,z in enumerate(g) if z]
        # Force rate 4 without affecting the given six entries.
        items.append((7,28))
        h = max(z for _,z in items)
        need(profits(items,6) == list(g), 'finite prefix')
        need(profits(items,35)[35] == 140, 'prescribed rate')
        filled = [(1,h)]+[(k,h*k+z) for k,z in items]
        need(profits(filled,35) == [h*i+x for i,x in enumerate(profits(items,35))],
             'fill and shift')
    sample = []
    for items in [[(2,1)], [(3,2),(4,3)], [(5,3)]]:
        h, k = max(b for a,b in items), max(a for a,b in items)
        filled = [(1,0)]+items
        w = 4*h
        s,p,q = 4*w,5*w,40*w-36
        R = 36000*p*k
        A = sum((s+h)*a+b for a,b in filled)
        N = R*(A+(p+q)*sum(a for a,b in filled))
        B = N-A+s+h
        P = profits(items,16)
        for n in range(1,17):
            for v in product(range(n+1), repeat=len(filled)):
                weight = sum(x*a for x,(a,b) in zip(v,filled))
                value = sum(x*b for x,(a,b) in zip(v,filled))
                for partial in range(k):
                    K = weight+partial
                    U = h*K+value
                    delta = h*n+P[n]-U
                    need(delta >= (h*(n-K) if K<=n else -2*h*(K-n)), 'profit bound')
                    trials += 1
                    bad += int(n==1 and K==0 and 2*delta+w*(K-n)<2*abs(K-n))
        need(h+P[1] < h+items[0][1], 'partial profit counterexample')
        sample.append(dict(items=items, w=w, s=s, p=p, q=q, R=R, N=N, A=A, B=B,
                           first_ten=P[1:11], n6=6*B+P[6]))
    main = sample[1]
    need(main['A']==413 and main['B']==38404799638 and main['R']==8640000,
         'worked example')
    need(main['first_ten']==[0,0,2,3,3,4,5,6,6,7], 'profile')
    need(bad==3, 'false underweight averaging')
    family = 0
    for bits in product((1,2), repeat=9):
        c = (0,1)+bits
        g = [i-v for i,v in enumerate(c)]
        need(all(0 <= g[i]+g[j] <= g[i+j] <= 10
                 for i in range(1,11) for j in range(1,11-i)), 'counting family')
        family += 1
    return dict(length_six=ntable, legal=valid, weight_choices=trials,
                length_ten_counting_family=family,
                wrong_averaging_rejected=bad, examples=sample)


def constants():
    total = 0
    for h,k,left in product(range(1,26),range(2,34),range(1,17)):
        w = 4*h
        p,q,s = 5*w,40*w-36,4*w
        e = 2*p*k*left
        R = 36000*p*k
        need((s+h)*k+h <= p*k, 'item dimension')
        need(1+2*4*4+1 <= 34, 'diagonal deficit')
        need(q*4 <= 160*w, 'inactive loss')
        need(q*4+38*(8+20)*w <= 1250*w, 'column loss')
        need(5*4+5*8+20 <= 80, 'row loss')
        need(4*4+8+20 <= 44, 'subrank loss')
        need(5*8+20 <= 200, 'support defect')
        need(34+1250+160 <= 1500, 'nullities')
        need(34*e+44*e+160*e+p*k*left <= 1500*e, 'zero products')
        need(160*e+q*k*left <= 200*e, 'error flattening')
        need(10*(1500+200)*e < R*left, 'recovery')
        total += 1
    return total


def main():
    out = {'block':[check_block(w) for w in (2,3,4,12)],
           'column_pairs':check_polynomial_columns(),
           'column_mixed':check_mixed_columns(),
           'matching':check_matching(),
           'quotients':check_pivots(),
           'active':check_first_quotients(),
           'mixed':check_mixed_quotients(),
           'maps':[check_lift(h,k,a,d) for h,k,a in ((1,1,0),(1,2,1),(3,3,2),(3,4,3))
                   for d in (3,4,5,6)],
           'packing':packing_tests(), 'constant_tuples':constants()}
    print(json.dumps(out,indent=2))


if __name__ == '__main__':
    main()
