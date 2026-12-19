import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Flux and transmission estimates for the separated scalar equation

The derivative entry of the real transfer matrix through a barrier
controls the outgoing Wronskian even when the two fluxes have the same
sign. All norms below are ordinary complex moduli.
-/

noncomputable section
open Complex
open scoped ComplexConjugate

namespace Kerr

def flux (u d : ℂ) : ℝ := (conj u * d).im

def wr (u d v h : ℂ) : ℂ := u * h - d * v

theorem flux_transfer (a b c e : ℝ) (z p : ℂ) (h : a * e - b * c = 1) :
    flux (a * z + b * p) (c * z + e * p) = flux z p := by
  unfold flux
  simp only [mul_im, mul_re, conj_re, conj_im, add_re, add_im, ofReal_re, ofReal_im]
  linear_combination (z.re * p.im - z.im * p.re) * h

theorem flux_identity (u d v h : ℂ) :
    ‖wr u d (conj v) (conj h)‖ ^ 2 =
      ‖wr u d v h‖ ^ 2 + 4 * flux u d * flux v h := by
  simp only [← Complex.normSq_eq_norm_sq, Complex.normSq_apply, wr, flux,
    sub_re, sub_im, mul_re, mul_im, conj_re, conj_im]
  ring

theorem opposite_flux (u d v h : ℂ) (hs : flux u d * flux v h = -1) :
    2 ≤ ‖wr u d v h‖ := by
  have hi := flux_identity u d v h
  rw [mul_assoc 4, hs] at hi
  nlinarith [sq_nonneg ‖wr u d (conj v) (conj h)‖, norm_nonneg (wr u d v h)]

theorem reflected_bound (u d v h : ℂ) (hu : |flux u d| = 1) (hv : |flux v h| = 1) :
    ‖wr u d (conj v) (conj h)‖ ≤ ‖wr u d v h‖ + 2 := by
  have hs : flux u d * flux v h ≤ 1 := by
    apply (le_abs_self _).trans
    rw [abs_mul, hu, hv, one_mul]
  nlinarith [flux_identity u d v h, norm_nonneg (wr u d v h),
    norm_nonneg (wr u d (conj v) (conj h))]

theorem derivative_bound (u d v h : ℂ) (hu : |flux u d| = 1) (hv : |flux v h| = 1) :
    ‖d‖ ≤ ‖h‖ * (‖wr u d v h‖ + 1) := by
  have hx : wr u d v h * conj h - wr u d (conj v) (conj h) * h =
      d * (conj v * h - v * conj h) := by unfold wr; ring
  have hy : conj v * h - v * conj h = (2 : ℂ) * flux v h * I := by
    apply Complex.ext <;>
      simp [flux, mul_im, mul_re]
    ring
  rw [hy] at hx
  have ht := norm_sub_le (wr u d v h * conj h) (wr u d (conj v) (conj h) * h)
  rw [hx] at ht
  simp only [norm_mul, norm_conj, norm_I, Complex.norm_real, Real.norm_eq_abs, hv,
    norm_ofNat, mul_one] at ht
  nlinarith [mul_le_mul_of_nonneg_right (reflected_bound u d v h hu hv) (norm_nonneg h)]

theorem barrier_transfer (a b c e : ℝ) (z p v h : ℂ)
    (hdet : a * e - b * c = 1) (hz : |flux z p| = 1) (hv : |flux v h| = 1) :
    |c| ≤ ‖p‖ * ‖h‖ * (‖wr (a * z + b * p) (c * z + e * p) v h‖ + 1) := by
  have heq : flux (c * z + e * p) p = c * flux z p := by
    simp only [flux, mul_im, mul_re, conj_re, conj_im, add_re, add_im, ofReal_re,
      ofReal_im]
    ring
  have hlow : |c| ≤ ‖c * z + e * p‖ * ‖p‖ := by
    have hh := Complex.abs_im_le_norm (conj ((c : ℂ) * z + e * p) * p)
    change |flux (c * z + e * p) p| ≤ _ at hh
    rwa [heq, abs_mul, hz, mul_one, norm_mul, norm_conj] at hh
  refine hlow.trans ?_
  have hu := derivative_bound (a * z + b * p) (c * z + e * p) v h
    (by rw [flux_transfer a b c e z p hdet]; exact hz) hv
  convert mul_le_mul_of_nonneg_right hu (norm_nonneg p) using 1
  ring

/-- A real transfer through a large barrier prevents an arbitrarily
small outgoing Wronskian. No assumption on the relative flux signs. -/
theorem strong_barrier (a b c e : ℝ) (z p v h : ℂ)
    (hdet : a * e - b * c = 1) (hz : |flux z p| = 1) (hv : |flux v h| = 1)
    (hc : 2 * ‖p‖ * ‖h‖ < c) :
    1 < ‖wr (a * z + b * p) (c * z + e * p) v h‖ := by
  by_contra! ht
  have hc' := (le_abs_self c).trans (barrier_transfer a b c e z p v h hdet hz hv)
  have hn := mul_le_mul_of_nonneg_left (add_le_add_left ht 1)
    (mul_nonneg (norm_nonneg p) (norm_nonneg h))
  linarith

/-- Imaginary part of the potential on the translated line, after
multiplication by the conjugate frequency. The parameter t is the
reciprocal modulus of the product of the two end frequencies. -/
theorem rotated_potential (w k B : ℂ) (Q t m s D : ℝ)
    (hphase : B ^ 2 = w * k * t) :
    (((2 * w + B * Q)^2 -
      ((D : ℂ) + 1/4 + s * w^2 - 2 * m * w)) * conj w).im =
    normSq w * ((4 - s) * w.im + 4 * Q * B.im + Q^2 * k.im * t) +
      (D + 1/4) * w.im := by
  have he :
      ((2 * w + B * Q)^2 - ((D : ℂ) + 1/4 + s * w^2 - 2 * m * w)) * conj w =
      (((4 : ℂ) - s) * w + 4 * Q * B + (Q : ℂ)^2 * k * t + 2 * m) *
        (w * conj w) - ((D : ℂ) + 1/4) * conj w := by
    linear_combination (Q : ℂ)^2 * conj w * hphase
  rw [he, Complex.mul_conj]
  simp [mul_im, mul_re, pow_two]
  ring

theorem strict_rotated_sign (w k B : ℂ) (Q t m s D : ℝ)
    (hphase : B ^ 2 = w * k * t) (hw : w ≠ 0) (hi : 0 ≤ w.im)
    (hk : 0 ≤ k.im) (hb : 0 < B.im) (hq : 0 < Q) (ht : 0 < t)
    (hs : s ≤ 1) (hd : 0 ≤ D) :
    0 < (((2 * w + B * Q)^2 -
      ((D : ℂ) + 1/4 + s * w^2 - 2 * m * w)) * conj w).im := by
  rw [rotated_potential w k B Q t m s D hphase]
  have hw' : 0 < normSq w := Complex.normSq_pos.mpr hw
  have hs' : 0 < 4 - s := by linarith
  positivity

#print axioms strong_barrier
#print axioms rotated_potential
#print axioms strict_rotated_sign
#print axioms flux_transfer
#print axioms flux_identity
#print axioms opposite_flux
#print axioms reflected_bound
#print axioms derivative_bound
#print axioms barrier_transfer
end Kerr
