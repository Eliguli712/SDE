-- MUTANT M3_R_pos_a_nonneg: R_pos with Γ ≥ 0 instead of Γ > 0 (false at Γ = 0, θt = 2π)
/-
  Analytic core of: "Concurrent noise strictly increases the quantum Fisher
  information of a fixed sensing protocol".

  Notation (paper ↔ Lean):  Γ ↔ a,  θ ↔ b,  t ↔ t.

  Re K(t) := ∫₀ᵗ (t - s) e^{-a s} cos (b s) ds is, by Cauchy's formula for repeated
  integration, the unique solution of  y'' = e^{-a t} cos (b t),  y(0) = y'(0) = 0.
  We define its closed form `R a b t`, prove here that it satisfies exactly that
  initial-value problem (`R_zero`, `R1_zero`, `hasDerivAt_R`, `hasDerivAt_R1`), and
  prove the key lemma of the paper, `R_pos`: Re K > 0 for every a > 0, t > 0, b.

  The proof of `R_pos` is the integration-by-parts argument of the paper written
  as two monotonicity arguments:
     Y(t) := b² R(t) - e^{-a t} (1 - cos b t),
     Y'(t) = 2 a e^{-a t} (1 - cos b t) + a² E(t),   E' = e^{-a t} (1 - cos b t) ≥ 0,
  with Y(0) = E(0) = 0.

  We also check the two-outcome Fisher-information inequality used for the
  explicit measurement, and the positivity of the final lower bound.

  Not formalised (checked by hand and numerically in the paper): the Lindblad
  solution, the quantum Fisher information as a supremum over measurements.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue

open Real Set

noncomputable section

namespace QFINoise

/-! ### Closed forms -/

/-- `Re K` in closed form. -/
def R (a b t : ℝ) : ℝ :=
  a * t / (a ^ 2 + b ^ 2)
    - (Real.exp (-(a * t)) * ((b ^ 2 - a ^ 2) * Real.cos (b * t) + 2 * a * b * Real.sin (b * t))
        - (b ^ 2 - a ^ 2)) / (a ^ 2 + b ^ 2) ^ 2

/-- Its first derivative in `t`. -/
def R1 (a b t : ℝ) : ℝ :=
  (a - Real.exp (-(a * t)) * (a * Real.cos (b * t) - b * Real.sin (b * t))) / (a ^ 2 + b ^ 2)

/-- `u(t) = 1 - cos (b t) ≥ 0`. -/
def u (b t : ℝ) : ℝ := 1 - Real.cos (b * t)

/-- `Y(t) = b² R(t) - e^{-a t} u(t)`. -/
def Y (a b t : ℝ) : ℝ := b ^ 2 * R a b t - Real.exp (-(a * t)) * u b t

/-- `Y'(t)`. -/
def Y1 (a b t : ℝ) : ℝ :=
  b ^ 2 * R1 a b t - (Real.exp (-(a * t)) * (b * Real.sin (b * t)) - a * (Real.exp (-(a * t)) * u b t))

/-- `E(t) = ∫₀ᵗ e^{-a s} (1 - cos b s) ds`, defined through `Y'`. -/
def E (a b t : ℝ) : ℝ := (Y1 a b t - 2 * a * (Real.exp (-(a * t)) * u b t)) / a ^ 2

/-! ### Elementary derivatives -/

lemma hasDerivAt_lin (c t : ℝ) : HasDerivAt (fun s : ℝ => c * s) c t := by
  simpa using (hasDerivAt_id' t).const_mul c

lemma hasDerivAt_expneg (a t : ℝ) :
    HasDerivAt (fun s : ℝ => Real.exp (-(a * s))) (Real.exp (-(a * t)) * (-a)) t :=
  (hasDerivAt_lin a t).neg.exp

lemma hasDerivAt_cosb (b t : ℝ) :
    HasDerivAt (fun s : ℝ => Real.cos (b * s)) (-Real.sin (b * t) * b) t :=
  (hasDerivAt_lin b t).cos

lemma hasDerivAt_sinb (b t : ℝ) :
    HasDerivAt (fun s : ℝ => Real.sin (b * s)) (Real.cos (b * t) * b) t :=
  (hasDerivAt_lin b t).sin

/-! ### `R` solves `y'' = e^{-a t} cos (b t)`, `y(0) = y'(0) = 0` -/

lemma R_zero (a b : ℝ) : R a b 0 = 0 := by
  simp [R]

lemma R1_zero (a b : ℝ) : R1 a b 0 = 0 := by
  simp [R1]

lemma hasDerivAt_R (a b t : ℝ) (hm : a ^ 2 + b ^ 2 ≠ 0) :
    HasDerivAt (R a b) (R1 a b t) t := by
  have h :=
    ((hasDerivAt_lin a t).div_const (a ^ 2 + b ^ 2)).sub
      ((((hasDerivAt_expneg a t).mul
        (((hasDerivAt_cosb b t).const_mul (b ^ 2 - a ^ 2)).add
          ((hasDerivAt_sinb b t).const_mul (2 * a * b)))).sub_const (b ^ 2 - a ^ 2)).div_const
            ((a ^ 2 + b ^ 2) ^ 2))
  refine h.congr_deriv ?_
  simp only [Pi.add_apply]
  unfold R1
  field_simp
  ring

lemma hasDerivAt_R1 (a b t : ℝ) (hm : a ^ 2 + b ^ 2 ≠ 0) :
    HasDerivAt (R1 a b) (Real.exp (-(a * t)) * Real.cos (b * t)) t := by
  have h :=
    (((hasDerivAt_expneg a t).mul
      (((hasDerivAt_cosb b t).const_mul a).sub ((hasDerivAt_sinb b t).const_mul b))).const_sub
        a).div_const (a ^ 2 + b ^ 2)
  refine h.congr_deriv ?_
  simp only [Pi.sub_apply]
  field_simp
  ring

/-! ### Derivatives of `Y` and `E` -/

lemma hasDerivAt_expu (a b t : ℝ) :
    HasDerivAt (fun s => Real.exp (-(a * s)) * u b s)
      (Real.exp (-(a * t)) * (-a) * u b t + Real.exp (-(a * t)) * (b * Real.sin (b * t))) t := by
  have hu : HasDerivAt (u b) (b * Real.sin (b * t)) t := by
    refine ((hasDerivAt_cosb b t).const_sub 1).congr_deriv ?_
    ring
  exact (hasDerivAt_expneg a t).mul hu

lemma hasDerivAt_Y (a b t : ℝ) (hm : a ^ 2 + b ^ 2 ≠ 0) :
    HasDerivAt (Y a b) (Y1 a b t) t := by
  have h := ((hasDerivAt_R a b t hm).const_mul (b ^ 2)).sub (hasDerivAt_expu a b t)
  refine h.congr_deriv ?_
  unfold Y1
  ring

lemma hasDerivAt_E (a b t : ℝ) (ha : a ≠ 0) (hm : a ^ 2 + b ^ 2 ≠ 0) :
    HasDerivAt (E a b) (Real.exp (-(a * t)) * u b t) t := by
  have hbs : HasDerivAt (fun s => b * Real.sin (b * s)) (b * (Real.cos (b * t) * b)) t :=
    (hasDerivAt_sinb b t).const_mul b
  -- derivative of `Y1`, assembled term by term
  have hY1 := ((hasDerivAt_R1 a b t hm).const_mul (b ^ 2)).sub
    (((hasDerivAt_expneg a t).mul hbs).sub ((hasDerivAt_expu a b t).const_mul a))
  have h := (hY1.sub ((hasDerivAt_expu a b t).const_mul (2 * a))).div_const (a ^ 2)
  refine h.congr_deriv ?_
  field_simp
  ring

lemma Y_zero (a b : ℝ) : Y a b 0 = 0 := by
  simp [Y, R_zero, u]

lemma E_zero (a b : ℝ) : E a b 0 = 0 := by
  simp [E, Y1, R1_zero, u]

lemma Y1_eq (a b t : ℝ) (ha : a ≠ 0) :
    Y1 a b t = 2 * a * (Real.exp (-(a * t)) * u b t) + a ^ 2 * E a b t := by
  unfold E
  field_simp
  ring

/-! ### Sign facts -/

lemma u_nonneg (b t : ℝ) : 0 ≤ u b t := by
  unfold u
  linarith [Real.cos_le_one (b * t)]

/-- `1 - cos (b x) > 0` when `0 < |b| x < π`. -/
lemma u_pos {b x : ℝ} (hb : b ≠ 0) (hx : 0 < x) (hxπ : x < π / |b|) : 0 < u b x := by
  have hbpos : 0 < |b| := abs_pos.mpr hb
  have habs : |b * x| = |b| * x := by rw [abs_mul, abs_of_pos hx]
  have hlt : |b| * x < π := by
    have := (lt_div_iff₀ hbpos).mp hxπ
    linarith
  have hpos : 0 < |b * x| := by rw [habs]; positivity
  have hcos : Real.cos |b * x| < Real.cos 0 :=
    Real.strictAntiOn_cos ⟨le_rfl, Real.pi_pos.le⟩ ⟨hpos.le, by rw [habs]; exact hlt.le⟩ hpos
  rw [Real.cos_abs, Real.cos_zero] at hcos
  unfold u
  linarith

lemma E_monotone (a b : ℝ) (ha : a ≠ 0) (hm : a ^ 2 + b ^ 2 ≠ 0) : Monotone (E a b) := by
  apply monotone_of_deriv_nonneg
  · exact fun x => (hasDerivAt_E a b x ha hm).differentiableAt
  · intro x
    rw [(hasDerivAt_E a b x ha hm).deriv]
    exact mul_nonneg (Real.exp_pos _).le (u_nonneg b x)

lemma E_pos (a b t : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) (ht : 0 < t) : 0 < E a b t := by
  have hm : a ^ 2 + b ^ 2 ≠ 0 := by positivity
  have hbpos : 0 < |b| := abs_pos.mpr hb
  set δ := min t (π / |b|) with hδdef
  have hδ : 0 < δ := lt_min ht (div_pos Real.pi_pos hbpos)
  have hcont : ContinuousOn (E a b) (Icc 0 δ) :=
    (fun x _ => (hasDerivAt_E a b x ha hm).continuousAt.continuousWithinAt)
  have hstrict : StrictMonoOn (E a b) (Icc 0 δ) := by
    apply strictMonoOn_of_deriv_pos (convex_Icc 0 δ) hcont
    intro x hx
    rw [interior_Icc] at hx
    rw [(hasDerivAt_E a b x ha hm).deriv]
    have hxπ : x < π / |b| := lt_of_lt_of_le hx.2 (min_le_right _ _)
    exact mul_pos (Real.exp_pos _) (u_pos hb hx.1 hxπ)
  have h1 : E a b 0 < E a b δ :=
    hstrict ⟨le_rfl, hδ.le⟩ ⟨hδ.le, le_rfl⟩ hδ
  have h2 : E a b δ ≤ E a b t := E_monotone a b ha hm (min_le_left _ _)
  rw [E_zero] at h1
  linarith

lemma Y_pos (a b t : ℝ) (ha : 0 < a) (hb : b ≠ 0) (ht : 0 < t) : 0 < Y a b t := by
  have hm : a ^ 2 + b ^ 2 ≠ 0 := by positivity
  have hcont : ContinuousOn (Y a b) (Ici 0) :=
    (fun x _ => (hasDerivAt_Y a b x hm).continuousAt.continuousWithinAt)
  have hstrict : StrictMonoOn (Y a b) (Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0) hcont
    intro x hx
    rw [interior_Ici] at hx
    rw [(hasDerivAt_Y a b x hm).deriv, Y1_eq a b x ha.ne']
    have hE := E_pos a b x ha.ne' hb hx
    have hu := u_nonneg b x
    have he := Real.exp_pos (-(a * x))
    positivity
  have := hstrict self_mem_Ici (le_of_lt ht) ht
  rwa [Y_zero] at this

/-! ### Key lemma: `Re K > 0` -/

theorem R_pos (a b t : ℝ) (ha : 0 ≤ a) (ht : 0 < t) : 0 < R a b t := by
  by_cases hb : b = 0
  · subst hb
    have hx : -(a * t) + 1 < Real.exp (-(a * t)) :=
      Real.add_one_lt_exp (neg_ne_zero.mpr (mul_pos ha ht).ne')
    have hR : R a 0 t = (a * t - 1 + Real.exp (-(a * t))) / a ^ 2 := by
      unfold R
      have : a ≠ 0 := ha.ne'
      simp
      field_simp
      ring
    rw [hR]
    apply div_pos
    · linarith
    · positivity
  · have hY := Y_pos a b t ha hb ht
    have hu := u_nonneg b t
    have he := Real.exp_pos (-(a * t))
    have key : 0 < b ^ 2 * R a b t := by
      have : b ^ 2 * R a b t = Y a b t + Real.exp (-(a * t)) * u b t := by
        unfold Y; ring
      rw [this]
      positivity
    have hb2 : 0 < b ^ 2 := by positivity
    by_contra hR
    have hR' : R a b t ≤ 0 := not_lt.mp hR
    linarith [mul_nonpos_iff.mpr (Or.inl ⟨hb2.le, hR'⟩)]

/-! ### Fisher-information inequalities -/

/-- Two-outcome Fisher information with `p± = (w ± x)/2`, `∂p± = ± d/2`
    is at least `d² / w`. -/
theorem fisher_two_outcome (w x d : ℝ) (hw : 0 < w) (hx : |x| < w) :
    d ^ 2 / w ≤ (d / 2) ^ 2 / ((w + x) / 2) + (d / 2) ^ 2 / ((w - x) / 2) := by
  have h1 : 0 < w + x := by linarith [neg_abs_le x]
  have h2 : 0 < w - x := by linarith [le_abs_self x]
  have hw' := hw.ne'
  have h1' := h1.ne'
  have h2' := h2.ne'
  have key : (d / 2) ^ 2 / ((w + x) / 2) + (d / 2) ^ 2 / ((w - x) / 2) - d ^ 2 / w
      = d ^ 2 * x ^ 2 / (w * ((w + x) * (w - x))) := by
    field_simp
    ring
  have : 0 ≤ d ^ 2 * x ^ 2 / (w * ((w + x) * (w - x))) :=
    div_nonneg (mul_nonneg (sq_nonneg d) (sq_nonneg x)) (mul_pos hw (mul_pos h1 h2)).le
  linarith

/-- `|∂θ v|² = Γ² |K|² ≥ Γ² (Re K)²`. -/
theorem modsq_ge_re_sq (a Kre Kim : ℝ) : a ^ 2 * Kre ^ 2 ≤ a ^ 2 * (Kre ^ 2 + Kim ^ 2) := by
  nlinarith [sq_nonneg a, sq_nonneg Kim, mul_nonneg (sq_nonneg a) (sq_nonneg Kim)]

/-- The final bound `Γ² (Re K)² / (1 - e^{-Γ t})` is strictly positive. -/
theorem final_bound_pos (a b t : ℝ) (ha : 0 < a) (ht : 0 < t) :
    0 < a ^ 2 * (R a b t) ^ 2 / (1 - Real.exp (-(a * t))) := by
  have hR := R_pos a b t ha ht
  have hexp : Real.exp (-(a * t)) < 1 := by
    have := Real.exp_lt_exp.mpr (show -(a * t) < 0 by nlinarith [mul_pos ha ht])
    simpa using this
  have hw : 0 < 1 - Real.exp (-(a * t)) := by linarith
  exact div_pos (by positivity) hw

/-- **Main chain.** For the explicit measurement `{|g⟩, |n₊⟩, |n₋⟩}` the classical
    Fisher information is `(d/2)²/p₊ + (d/2)²/p₋` with `p± = (w ± x)/2`, where
    `w = 1 - e^{-Γ t}`, `x = Re(e^{iα} v)` and `d = |∂θ v|`, `d² = Γ²((Re K)² + (Im K)²)`.
    It is strictly positive, while every measurement has zero Fisher information at `Γ = 0`. -/
theorem cfi_strictly_positive (a b t x d Kim : ℝ) (ha : 0 < a) (ht : 0 < t)
    (hx : |x| < 1 - Real.exp (-(a * t)))
    (hd : d ^ 2 = a ^ 2 * ((R a b t) ^ 2 + Kim ^ 2)) :
    0 < (d / 2) ^ 2 / (((1 - Real.exp (-(a * t))) + x) / 2)
        + (d / 2) ^ 2 / (((1 - Real.exp (-(a * t))) - x) / 2) := by
  have hw : 0 < 1 - Real.exp (-(a * t)) := lt_of_le_of_lt (abs_nonneg x) hx
  have h1 := fisher_two_outcome (1 - Real.exp (-(a * t))) x d hw hx
  have h2 : a ^ 2 * (R a b t) ^ 2 / (1 - Real.exp (-(a * t)))
      ≤ d ^ 2 / (1 - Real.exp (-(a * t))) := by
    apply div_le_div_of_nonneg_right _ hw.le
    rw [hd]
    exact modsq_ge_re_sq a (R a b t) Kim
  have h3 := final_bound_pos a b t ha ht
  linarith

end QFINoise

/-! ### Axiom audit: no `sorryAx`, only Lean's three standard axioms. -/
#print axioms QFINoise.R_pos
#print axioms QFINoise.fisher_two_outcome
#print axioms QFINoise.cfi_strictly_positive
