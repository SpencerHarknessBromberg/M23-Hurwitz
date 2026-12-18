// (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
// Provided as is, without warranty of any kind; the authors accept no liability for any use.
use std::collections::{HashMap, HashSet, VecDeque};

const N: usize = 23;
type P = [u8; N];

fn ident() -> P { let mut p = [0u8; N]; for i in 0..N { p[i] = i as u8; } p }
fn cyc(s: &str) -> P {
    let mut p = ident();
    for grp in s.split('(').skip(1) {
        let body = grp.split(')').next().unwrap();
        let c: Vec<usize> = body.split(|ch: char| ch == ',' || ch == ' ').filter(|t| !t.is_empty()).map(|t| t.parse::<usize>().unwrap() - 1).collect();
        for k in 0..c.len() { p[c[k]] = c[(k + 1) % c.len()] as u8; }
    }
    p
}
fn rmul(a: &P, b: &P) -> P { let mut c = [0u8; N]; for i in 0..N { c[i] = b[a[i] as usize]; } c }
fn lmul(a: &P, b: &P) -> P { let mut c = [0u8; N]; for i in 0..N { c[i] = a[b[i] as usize]; } c }
fn inv(a: &P) -> P { let mut c = [0u8; N]; for i in 0..N { c[a[i] as usize] = i as u8; } c }
fn ctype(a: &P) -> Vec<usize> {
    let mut seen = [false; N]; let mut out = vec![];
    for i in 0..N { if !seen[i] { let mut l = 0; let mut j = i; while !seen[j] { seen[j] = true; j = a[j] as usize; l += 1; } out.push(l); } }
    out.sort_unstable_by(|x, y| y.cmp(x)); out
}
fn is_type(a: &P, big: usize, nbig: usize) -> bool { let t = ctype(a); t.iter().filter(|&&l| l == big).count() == nbig && t.iter().all(|&l| l == big || l == 1) }
fn is2a(a: &P) -> bool { is_type(a, 2, 8) }
fn is3a(a: &P) -> bool { is_type(a, 3, 6) }
fn transitive(gens: &[P]) -> bool {
    let mut seen = [false; N]; seen[0] = true; let mut st = vec![0usize]; let mut c = 1;
    while let Some(x) = st.pop() { for g in gens { let y = g[x] as usize; if !seen[y] { seen[y] = true; c += 1; st.push(y); } } }
    c == N
}
fn class_of(g: &P, gens: &[P]) -> Vec<P> {
    let mut seen: HashSet<P> = HashSet::new(); seen.insert(*g); let mut fr = vec![*g];
    while let Some(x) = fr.pop() { for s in gens { let y = rmul(&rmul(&inv(s), &x), s); if seen.insert(y) { fr.push(y); } } }
    seen.into_iter().collect()
}
fn count_fact(z: &P, c1: &[P], want: fn(&P) -> bool, right: bool) -> usize {
    c1.iter().filter(|u| { let v = if right { rmul(&inv(u), z) } else { lmul(&inv(u), z) }; want(&v) }).count()
}
fn canonical(t: &[P]) -> Vec<u8> {
    let mut gens: Vec<P> = t.to_vec(); for g in t { gens.push(inv(g)); }
    let mut best: Option<Vec<u8>> = None;
    for root in 0..N {
        let mut lab = [255u8; N]; lab[root] = 0; let mut nxt = 1u8; let mut q = VecDeque::new(); q.push_back(root);
        while let Some(x) = q.pop_front() { for g in &gens { let y = g[x] as usize; if lab[y] == 255 { lab[y] = nxt; nxt += 1; q.push_back(y); } } }
        let mut key = Vec::with_capacity(N * t.len());
        for g in t { let mut r = [0u8; N]; for x in 0..N { r[lab[x] as usize] = lab[g[x] as usize]; } key.extend_from_slice(&r); }
        if best.as_ref().map_or(true, |b| key < *b) { best = Some(key); }
    }
    best.unwrap()
}
fn unkey(k: &[u8], m: usize) -> Vec<P> { (0..m).map(|j| { let mut p = [0u8; N]; p.copy_from_slice(&k[j * N..(j + 1) * N]); p }).collect() }
fn qmove(t: &[P], i: usize, mul: fn(&P, &P) -> P) -> Vec<P> {
    let mut o = t.to_vec(); let (a, b) = (t[i], t[i + 1]); o[i] = mul(&mul(&a, &b), &inv(&a)); o[i + 1] = a; o
}
fn orbit(seed: &[P], moves: &[Vec<usize>], mul: fn(&P, &P) -> P) -> Vec<Vec<u8>> {
    let m = seed.len(); let s0 = canonical(seed);
    let mut pos: HashMap<Vec<u8>, usize> = HashMap::new(); pos.insert(s0.clone(), 0);
    let mut states = vec![s0]; let mut i = 0;
    while i < states.len() {
        let t = unkey(&states[i], m);
        for word in moves { let mut u = t.clone(); for &k in word { u = qmove(&u, k, mul); } let c = canonical(&u); if !pos.contains_key(&c) { pos.insert(c.clone(), states.len()); states.push(c); } }
        i += 1;
    }
    states
}
fn check(name: &str, ok: bool, all: &mut bool) { println!("{} {}", name, ok); *all &= ok; }

fn main() {
    let mut all = true;
    let f = [cyc("(1 7)(2 20)(4 11)(5 10)(6 18)(9 21)(16 23)(17 22)"), cyc("(1 20)(2 7)(5 10)(6 9)(8 14)(13 19)(17 22)(18 21)"),
             cyc("(1 21 2)(3 23 14)(4 16 18)(5 8 9)(6 12 22)(13 15 20)"), cyc("(2 6 22 12 21)(3 8 5 18 23)(4 9 14 16 11)(7 20 15 19 13)")];
    check("FOUR_BRANCH_PRODUCT_ONE_RIGHT", rmul(&rmul(&rmul(&f[0], &f[1]), &f[2]), &f[3]) == ident(), &mut all);
    let c2 = class_of(&f[0], &f); let c3 = class_of(&f[2], &f);
    println!("CLASS_SIZES_2A_3A {} {}", c2.len(), c3.len());
    check("CLASS_SIZES", c2.len() == 3795 && c3.len() == 56672, &mut all);
    let n33 = count_fact(&f[0], &c3, is3a, true); let n22 = count_fact(&f[0], &c2, is2a, true);
    println!("FACTORIZATIONS_3A3A_2A {} 2A2A_2A {}", n33, n22);
    check("FACTORIZATIONS", n33 == 2688 && n22 == 98, &mut all);
    let dinv = inv(&f[3]); let (mut tot, mut tr) = (0usize, 0usize);
    for a in &c2 { for b in &c2 { let c = rmul(&inv(&rmul(a, b)), &dinv); if is3a(&c) { tot += 1; if transitive(&[*a, *b, c, f[3]]) { tr += 1; } } } }
    println!("FIXED_5A_PRODUCT_ONE {} TRANSITIVE {} CLASSES {}", tot, tr, tr / 15);
    check("FIXED_5A_SEARCH", tot == 127200 && tr == 14700 && tr % 15 == 0 && tr / 15 == 980, &mut all);
    let full = orbit(&f, &[vec![0], vec![1], vec![2]], rmul);
    let pattern = full.iter().filter(|k| { let t = unkey(k, 4); t.iter().map(|g| { let c = ctype(g); c[0] }).collect::<Vec<_>>() == vec![2, 2, 3, 5] }).count();
    println!("FOUR_BRANCH_ALL_ORDERINGS {} ORDERED_PATTERN {}", full.len(), pattern);
    check("FOUR_BRANCH_ORBITS", full.len() == 11760 && pattern == 980, &mut all);
    let seed = [cyc("(2 6)(4 12)(5 8)(10 17)(13 22)(14 19)(15 16)(20 21)"), cyc("(1 15)(2 19)(3 8)(4 17)(6 7)(11 23)(12 21)(14 18)"),
                cyc("(2 7)(4 13)(6 8)(9 22)(10 11)(14 17)(15 20)(16 18)"), cyc("(1 20)(3 7)(4 18)(6 19)(9 22)(10 23)(13 17)(14 16)"),
                cyc("(3 19 14)(4 21 15)(5 7 8)(10 17 11)(12 16 20)(13 22 18)")];
    let p5 = seed.iter().fold(ident(), |acc, g| lmul(&acc, g));
    check("FIVE_BRANCH_PRODUCT_ONE_LEFT", p5 == ident(), &mut all);
    let comp5 = orbit(&seed, &[vec![0], vec![1], vec![2], vec![3, 3]], lmul);
    println!("FIVE_BRANCH_COLORED_COMPONENT {}", comp5.len());
    check("FIVE_BRANCH_COMPONENT", comp5.len() == 21456, &mut all);
    let hg1 = cyc("(1,11)(2,23)(3,8)(4,16)(5,21)(7,20)(15,19)(18,22)");
    let hg2 = cyc("(1,2,3,4,10,11,12,7,19,18,8,6,9,16,17,21,22,5,14,20,13,15,23)");
    let hg3 = cyc("(1,2,11,10,16,9,6,3,23,19,20,14,21,17,4,8,22,5,18,15,13,7,12)");
    check("PUBLISHED_TRIPLE_PRODUCT_ONE_RIGHT", rmul(&rmul(&hg1, &hg2), &hg3) == ident(), &mut all);
    let a2 = cyc("(1 2 15)(3 12 7)(4 8 18)(6 23 14)(9 10 16)(11 21 17)"); let b2 = cyc("(2 17 18)(3 6 7)(5 8 22)(9 14 11)(12 15 13)(19 20 23)");
    let a3 = cyc("(1 9 16)(2 18 8)(3 7 22)(4 10 11)(5 13 19)(15 17 21)"); let b3 = cyc("(1 8 6)(2 22 19)(3 11 12)(5 14 20)(7 13 21)(15 23 16)");
    check("REFINEMENT_LEFT_G2_IS_PUBLISHED_G3", lmul(&a2, &b2) == hg3 && lmul(&a3, &b3) == hg2, &mut all);
    let h2 = class_of(&hg1, &[hg1, hg2]); let h3 = class_of(&a2, &[hg1, hg2]);
    for (nm, z) in [("PUBLISHED_G2", hg2), ("PUBLISHED_G3", hg3)] {
        let n33 = count_fact(&z, &h3, is3a, true); let n22 = count_fact(&z, &h2, is2a, true);
        let n23 = count_fact(&z, &h2, is3a, true); let n32 = count_fact(&z, &h3, is2a, true);
        println!("{} 3A3A {} 2A2A {} 2A3A {} 3A2A {}", nm, n33, n22, n23, n32);
        check(nm, n33 == 138 && n22 == 0 && n23 == 0 && n32 == 0, &mut all);
    }
    println!("ALL_RUST_CHECKS_PASS {}", all);
    std::process::exit(if all { 0 } else { 1 });
}
