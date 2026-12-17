/-
# Exactness proofs for the cpp-optimization branch

This file formalizes *why* the optimizations in commits 7ad1440 and e3c0df8 are
bitwise-exact, and machine-checks the argument with Lean 4 (no Mathlib needed).

## The model

* C++ `reell` (= `double`) is modeled by Lean's core `Float`, whose kernel
  reduction is IEEE-754 binary64. Each primitive (`+`, `-`, `*`, `/`, `<`, ...)
  is a *deterministic function of its input bits*: same bits in, same bits out.
* libm calls (`tan`, `atan`, ...) are modeled as `opaque` constants `Float → Float`.
  `opaque` means "no definition", but a constant of function type is still a
  *function*: `tanF x` applied twice is the same term, hence definitionally
  equal. This is exactly the determinism assumption that holds for a fixed
  libm on a fixed platform (and is confirmed empirically by the golden diff).

Under this model, "bitwise identical output" reduces to: *the optimized program
applies the same primitive operations to the same values, in the same order,
for every output*. The theorems below prove exactly that for each change:

1. `ptc_fusion` / `fused_update_exact` — `LE_rapidtheta::PTC_and_prime` (one `tan`)
   equals calling `PTC` and `PTCprime` separately (two `tan`s of the same argument),
   and `LE_phaseneuron::evolve_spike_and_calcJacElem` equals the old
   `calc_JacElem_postsynaptic` + `evolve_spike` pair.
2. `fast_path_exact` — the all-phase fast path in
   `LE_network::calcJacobian_and_updateNeurons` (fill all diagonals with 1, then
   overwrite only postsynaptic neurons) equals the original per-neuron branchy
   loop, given the synapse list has distinct postsynaptic indices (guaranteed:
   adjacency lists are sorted and autapses are removed in `set_synapses`).
   The release-rng draws happen in the same order on both paths (one draw per
   synapse in list order, plus the dummy draw for an empty list), which the
   definitions make syntactically identical (`drawAll`).
3. `row_copy_exact` — `LE_ons::orthonormalizeONS` reading the normalized row
   through a bit-exact scratch copy is the same function of the row.

Run with:  lean proofs/Exactness.lean
-/

set_option maxRecDepth 100000

/-! ## libm as deterministic opaque functions -/

opaque tanF : Float → Float
opaque atanF : Float → Float

/-! ## 1. PTC / PTCprime fusion (LE_rapidtheta) -/

/-- Original `LE_rapidtheta::PTC`, transcribed operation-for-operation
    (C++: `phi = (state-phiG)/2; c /= w/2; ...; return phi + phiG`). -/
def ptc (s phiG w AS rap c : Float) : Float :=
  let phi := (s - phiG) / 2
  let wHalf := w / 2
  let c'  := c / wHalf
  if phi <= 0 then
    let t := tanF (AS * phi)
    if c' > 0 && (-t < c') then
      2 * atanF (rap * (t + c')) / AS / rap + phiG
    else
      2 * atanF (t + c') / AS + phiG
  else
    let t := tanF ((rap * AS) * phi)
    if c' <= 0 && (t < -(rap * c')) then
      2 * atanF (t / rap + c') / AS + phiG
    else
      2 * atanF (t + rap * c') / AS / rap + phiG

/-- Original `LE_rapidtheta::PTCprime`. -/
def ptcprime (s phiG w AS rap c : Float) : Float :=
  let phi := (s - phiG) / 2
  let wHalf := w / 2
  let c'  := c / wHalf
  if phi <= 0 then
    let t := tanF (AS * phi)
    let d := if c' > 0 && (-t < c') then rap * (t + c') else t + c'
    (t * t + 1) / (d * d + 1)
  else
    let t := tanF ((rap * AS) * phi)
    let d := if c' <= 0 && (t < -(rap * c')) then t / rap + c' else t + rap * c'
    (t * t + 1) / (d * d + 1)

/-- Optimized `LE_rapidtheta::PTC_and_prime`: the `tan` of the pre-spike phase is
    evaluated once and shared; every other expression is textually identical. -/
def ptcAndPrime (s phiG w AS rap c : Float) : Float × Float :=
  let phi := (s - phiG) / 2
  let wHalf := w / 2
  let c'  := c / wHalf
  if phi <= 0 then
    let t := tanF (AS * phi)
    if c' > 0 && (-t < c') then
      let d := rap * (t + c')
      (2 * atanF d / AS / rap + phiG, (t * t + 1) / (d * d + 1))
    else
      let d := t + c'
      (2 * atanF d / AS + phiG, (t * t + 1) / (d * d + 1))
  else
    let t := tanF ((rap * AS) * phi)
    if c' <= 0 && (t < -(rap * c')) then
      let d := t / rap + c'
      (2 * atanF d / AS + phiG, (t * t + 1) / (d * d + 1))
    else
      let d := t + rap * c'
      (2 * atanF d / AS / rap + phiG, (t * t + 1) / (d * d + 1))

/-- The fused evaluation is *definitionally* equal to the two separate calls:
    same primitives, same values, same order (the shared `tanF` application is
    one term on both sides after zeta-reduction). -/
theorem ptc_fusion (s phiG w AS rap c : Float) :
    ptcAndPrime s phiG w AS rap c = (ptc s phiG w AS rap c, ptcprime s phiG w AS rap c) := by
  simp only [ptc, ptcprime, ptcAndPrime]
  split <;> split <;> rfl

/-! ## 1b. Fused postsynaptic update (LE_phaseneuron) -/

/-- `LE_phaseneuron::evolve_spike_and_calcJacElem` (fused): new phase, diagonal and
    nondiagonal Jacobian elements. `jac[1] = w/tauM/dummy*(1 - jac[0])` as in C++. -/
def updateFused (s dummy w tauM phiG AS rap c : Float) : Float × Float × Float :=
  let p  := (ptcAndPrime s phiG w AS rap c).1
  let pr := (ptcAndPrime s phiG w AS rap c).2
  (p, pr, w / tauM / dummy * (1 - pr))

/-- The old sequence: `calc_JacElem_postsynaptic` (PTCprime + jac[1]) followed by
    `evolve_spike` (PTC). -/
def updateSeparate (s dummy w tauM phiG AS rap c : Float) : Float × Float × Float :=
  let pr := ptcprime s phiG w AS rap c
  let p  := ptc s phiG w AS rap c
  (p, pr, w / tauM / dummy * (1 - pr))

theorem fused_update_exact (s dummy w tauM phiG AS rap c : Float) :
    updateFused s dummy w tauM phiG AS rap c =
    updateSeparate s dummy w tauM phiG AS rap c := by
  simp [updateFused, updateSeparate, ptc_fusion]

/-! ## 2. Fast path for all-phase networks (LE_network::calcJacobian_and_updateNeurons)

The original loop visits every neuron `n` and branches:
`postsynaptic -> (release ? fused-write : (1, 0))`, `spiking -> (1, stale)`,
`else -> (1, stale)`. The fast path fills every diagonal with 1 first, then
overwrites only the postsynaptic neurons. With distinct postsynaptic indices the
two are the same function (proved below), and the rng draws are the identical
`drawAll` fold on both sides. -/

structure Syn where
  post : Nat
  cplg : Float
  prob : Float

/-- Point update of a function (core has no `Function.update`). -/
def upd {α β : Type} [DecidableEq α] (f : α → β) (a : α) (v : β) : α → β :=
  fun x => if x = a then v else f x

@[simp] theorem upd_same {α β : Type} [DecidableEq α] (f : α → β) (a : α) (v : β) :
    upd f a v a = v := ite_eq_left rfl

theorem upd_ne {α β : Type} [DecidableEq α] (f : α → β) (a x : α) (v : β) (h : x ≠ a) :
    upd f a v x = f x := ite_eq_right h

/-- One release draw: `prob < 1 ? (uniform < prob) : true`. -/
inductive Rng | mk
instance : Inhabited Rng := ⟨Rng.mk⟩
opaque draw : Rng → Float × Rng

def release (rng : Rng) (prob : Float) : Bool × Rng :=
  if prob < 1 then let (u, r') := draw rng; (u < prob, r') else (true, rng)

/-- All release draws for a synapse list, in list order (one per synapse).
    Both the original loop and the fast path draw exactly this sequence:
    one draw per synapse when the loop reaches its postsynaptic neuron,
    plus one dummy draw (`prob = 0.0`) when the list is empty. -/
def drawAll : Rng → List Syn → Rng × List Bool
  | rng, [] => (rng, [])
  | rng, s :: ss =>
      let (b, r') := release rng s.prob
      let (r'', bs) := drawAll r' ss
      (r'', b :: bs)

/-- Per-synapse Jacobian write at a released synapse.
    Deterministic by `fused_update_exact`; the concrete value is irrelevant for
    the array-equality argument, so a stand-in is used. -/
def synJac (s : Syn) : Float × Float := (s.cplg, s.prob)

/-- The release-dependent write for synapse `s`, given the draw results. -/
def synWrite (rels : List Bool) (syns : List Syn) (s : Syn) : Float × Float :=
  let rel := (((syns.zip rels).find? (fun p => decide (p.1.post = s.post))).map Prod.snd).getD false
  if rel then synJac s else (1, 0)

/-- Fast path: fill all diagonals with 1, then fold the synapse list, overwriting
    postsynaptic neurons. -/
def fastJac (jacInit : Nat → Float × Float) (syns : List Syn) (rng : Rng) :
    Rng × (Nat → Float × Float) :=
  let rng0 := if syns.isEmpty then (release rng 0.0).2 else rng  -- dummy draw if empty
  let (rng1, rels) := drawAll rng0 syns
  (rng1, syns.foldl (fun acc s => upd acc s.post (synWrite rels syns s))
                    (fun n => (1, (jacInit n).2)))

/-- Original path: per-neuron branch, written as a lookup per neuron. -/
def origJac (jacInit : Nat → Float × Float) (syns : List Syn) (rng : Rng) :
    Rng × (Nat → Float × Float) :=
  let rng0 := if syns.isEmpty then (release rng 0.0).2 else rng
  let (rng1, rels) := drawAll rng0 syns
  (rng1, fun n => match syns.find? (fun s => decide (s.post = n)) with
                 | some s => synWrite rels syns s
                 | none => (1, (jacInit n).2))

/-- Helper: if no element of `l` satisfies `p`, then `l.find? p = none`. -/
theorem find?_eq_none_of_forall {α : Type} (p : α → Bool) : ∀ (l : List α),
    (∀ a ∈ l, p a = false) → l.find? p = none
  | [], _ => rfl
  | a :: as, h => by
    rw [List.find?_cons, h a (by simp)]
    exact find?_eq_none_of_forall p as (fun x hx => h x (by simp [hx]))

/-- Key lemma: folding `upd` over a list with distinct keys equals looking each key
    up with `find?`. -/
theorem foldl_upd_eq_branchy {β : Type} (f : Syn → β) :
    ∀ (syns : List Syn) (init : Nat → β), (syns.map Syn.post).Nodup →
    (syns.foldl (fun acc s => upd acc s.post (f s)) init) =
      fun n => match syns.find? (fun s => decide (s.post = n)) with
               | some s => f s
               | none => init n := by
  intro syns
  induction syns with
  | nil => intro init _; rfl
  | cons s ss ih =>
    intro init hnd
    have hmem : s.post ∉ ss.map Syn.post := (List.nodup_cons.mp hnd).1
    have hndss : (ss.map Syn.post).Nodup := (List.nodup_cons.mp hnd).2
    funext n
    rw [List.foldl_cons, List.find?_cons]
    by_cases h : s.post = n
    · rw [decide_eq_true_eq.mpr h]
      have hnone : ss.find? (fun t => decide (t.post = n)) = none := by
        apply find?_eq_none_of_forall
        intro t ht
        have hmem' : t.post ∈ ss.map Syn.post := List.mem_map.mpr ⟨t, ht, rfl⟩
        have hne : t.post ≠ n := by
          intro heq
          rw [heq] at hmem'
          rw [← h] at hmem'
          exact hmem hmem'
        simp [hne]
      have ih2 := ih (upd init s.post (f s)) hndss
      rw [ih2]
      dsimp only
      rw [hnone]
      dsimp only
      rw [← h]
      exact upd_same _ _ _
    · rw [decide_eq_false_iff_not.mpr h]
      have ih2 := ih (upd init s.post (f s)) hndss
      rw [ih2]
      dsimp only
      cases hx : ss.find? (fun t => decide (t.post = n)) with
      | none => exact upd_ne _ _ _ _ (Ne.symm h)
      | some t => rfl

/-- The fast path and the original branchy loop produce the same rng state and
    the same Jacobian array (given distinct postsynaptic indices). -/
theorem fast_path_exact (jacInit : Nat → Float × Float) (syns : List Syn) (rng : Rng)
    (hnd : (syns.map Syn.post).Nodup) :
    fastJac jacInit syns rng = origJac jacInit syns rng := by
  unfold fastJac origJac
  refine Prod.ext rfl ?_
  exact foldl_upd_eq_branchy
    (synWrite (drawAll (if syns.isEmpty then (release rng 0.0).2 else rng) syns).2 syns)
    syns (fun n => (1, (jacInit n).2)) hnd

/-! ## 3. ONS row copy (LE_ons::orthonormalizeONS) -/

/-- Reading a row through a bit-exact copy (`rowBuf[k] = row[k]`, a memcpy of
    doubles) is the same as reading the row: for any deterministic consumer
    `F : (Nat → Float) → α`, `F` applied to the copy equals `F` applied to the
    original. Hence the vectorized subtract loop (which reads the copy) computes
    exactly the same values as the original loop reading the row in place. -/
theorem row_copy_exact {α : Type} (F : (Nat → Float) → α) (row : Nat → Float) :
    F (fun k => row k) = F row :=
  rfl

/- Note: the projection reduction loop (`proj += onsJ[k]*onsI[k]`) is textually
   unchanged and evaluated in the same order, so no reassociation — the only
   thing that could change rounding — occurs. This is a statement about the C++
   source, confirmed end-to-end by the golden diff in `tests/`. -/

/-! ## Axiom audit: the proofs are `sorry`-free and depend only on the
    intended opaque constants (libm `tanF`/`atanF`, the rng `draw`) -/

#print axioms ptc_fusion
#print axioms fused_update_exact
#print axioms fast_path_exact
#print axioms row_copy_exact
