/* Zero-Supercon · α²F → Tc
 * Same formulas as zero_supercon/chain.py (Zb072 §11 + Allen–Dynes 1975).
 */
const A_BOHR = 0.529177210903;      // Å
const AKF = Math.cbrt(3 * Math.PI * Math.PI); // (3π²)^{1/3}, half filling
const N0 = 0.3713;                  // 3D cubic lattice, half filling
const Q2 = 18.97;                   // <q²>_FS
const M_E_TO_AMU = 1822.888486;     // 1 u = 1822.888 m_e

function compute(lam, wlog, w2, a, M, mode, muFixed) {
  const e2 = 2 * (a / A_BOHR) / (AKF * AKF);
  const mu = N0 * 4 * Math.PI * e2 / (Q2 + 4 * Math.PI * e2 * N0);
  const lnL = Math.log(AKF * Math.sqrt(M * M_E_TO_AMU / 2));
  const ms = mode === "fixed" ? muFixed : mu / (1 + mu * lnL);

  const den = lam - ms * (1 + 0.62 * lam);
  const mc = den > 0 ? wlog / 1.2 * Math.exp(-1.04 * (1 + lam) / den) : NaN;

  const D1 = 2.46 * (1 + 3.8 * ms);
  const D2 = 1.82 * (1 + 6.3 * ms) * w2 / wlog;
  const f1 = Math.pow(1 + Math.pow(lam / D1, 1.5), 1 / 3);
  const f2 = 1 + (w2 / wlog - 1) * lam * lam / (lam * lam + D2 * D2);
  const ad = f1 * f2 * mc;

  return { mu, ms, ratio: Math.exp(lnL), mc, f1, f2, ad, ok: Number.isFinite(mc) && mc > 0 };
}

const PRESETS = {
  nb:   { lam: 0.9377, wlog: 156.7,  w2: 185.0,  a: 3.3004,   M: 92.906 },
  mgb2: { lam: 0.6959, wlog: 846.34, w2: 889.25, a: 3.209239, M: 15.308333 },
  pb:   { lam: 1.1006, wlog: 63.07,  w2: 69.51,  a: 3.485824, M: 207.2 },
};

const $ = (id) => document.getElementById(id);

function fmt(x, digits = 4) {
  return Number.isFinite(x) ? x.toFixed(digits) : "–";
}

function render() {
  const lam = parseFloat($("lam").value);
  const wlog = parseFloat($("wlog").value);
  const w2 = parseFloat($("w2").value);
  const a = parseFloat($("a").value);
  const M = parseFloat($("M").value);
  const mode = document.querySelector('input[name="mus"]:checked').value;
  const muFixed = parseFloat($("mus_fixed").value);

  const out = compute(lam, wlog, w2, a, M, mode, muFixed);
  $("mu").textContent = fmt(out.mu, 5);
  $("mustar").textContent = fmt(out.ms, 5);
  $("ratio").textContent = fmt(out.ratio, 1);
  $("tmc").textContent = out.ok ? fmt(out.mc, 2) + " K" : "–";
  $("f").textContent = out.ok ? fmt(out.f1 * out.f2, 4) : "–";
  $("tad").textContent = out.ok ? fmt(out.ad, 2) + " K" : "–";
  $("warning").hidden = out.ok;
}

if (typeof document !== "undefined") {
  document.querySelectorAll("input").forEach((el) => el.addEventListener("input", render));
  document.querySelectorAll('input[name="mus"]').forEach((el) => el.addEventListener("change", render));
  document.querySelectorAll("[data-preset]").forEach((btn) => {
    btn.addEventListener("click", () => {
      const p = PRESETS[btn.dataset.preset];
      $("lam").value = p.lam; $("wlog").value = p.wlog; $("w2").value = p.w2;
      $("a").value = p.a; $("M").value = p.M;
      render();
    });
  });
  render();
}

if (typeof module !== "undefined") module.exports = { compute };
