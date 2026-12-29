/* Validate the browser core against the Python reference. */
const fs = require("fs");
const path = require("path");
const GNC = require("./gnc-core.js");

const P1 = path.join(__dirname, "..", "gnc-phase1");   // portability: relative to this file
const deckJson = JSON.parse(fs.readFileSync(path.join(P1, "aero-deck-REF-BF-202.json")));
console.log("reference tree: " + P1);
const REF = JSON.parse(fs.readFileSync(path.join(__dirname, "reference-vectors.json")));

const GEO = REF.geometry;

let fails = 0;
const report = (name, dev, tol) => {
  const ok = dev <= tol;
  if (!ok) fails++;
  console.log(`${ok ? "PASS" : "FAIL"}  ${name}: max dev ${dev.toExponential(2)} (tol ${tol.toExponential(1)})`);
};

// ---- 1. deck ---------------------------------------------------------------
const deck = GNC.buildDeck(GEO);
const keys = [["cn", "C_N_alpha"], ["ca", "C_A"], ["cma", "C_m_alpha"],
              ["cmd", "C_m_delta"], ["cnd", "C_N_delta"], ["sm", "SM_cal"]];
let worst = 0;
deck.rows.forEach((r, i) => {
  const ref = deckJson.deck[i];
  if (Math.abs(r.M - ref.M) > 1e-12) worst = Infinity;
  keys.forEach(([a, b]) => { worst = Math.max(worst, Math.abs(r[a] - ref[b])); });
});
report("deck coefficients (75 Mach points)", worst, 1e-9);

// ---- 2. gains --------------------------------------------------------------
const aero = GNC.makeAero(deck);
const dg = GNC.deriveGeometry(GEO);
const cfg = {
  mass: 75.0, propFraction: 0.40, thrust: 8000.0, isp: 220.0,
  S_ref: dg.S_ref, d: GEO.d, Iyy: 24.0, Ixx: 0.80,
  deltaMaxDeg: 20.0, deltaRateMaxDeg: 200.0, tauAct: 0.015,
  h0: 5000.0, v0: 500.0, fpa0Deg: 3.0,
  tgtPos0: [5000.0, 250.0, -5000.0], tgtVel0: [-180.0, 25.0, 0.0],
  tgtAcc: [0.0, 9.81, 0.0], navRatio: 4.0, aMax: 120.0, law: "APN",
  sigmaLosDegS: 0.05, zeta: 0.70, bwScale: 1.0,
  tEnd: 12.0, dt: 0.002, guidDiv: 5, stepAccel: null,
  disp: { mass: 0.02, cn: 0.10, ca: 0.10, thrust: 0.05, tau: 0.20,
          gain: 0.10, att_deg: 0.17, misalign_m: 0.0015 },
};
const g = GNC.gains(cfg, aero);
const gRef = REF.gains;
let gWorst = 0;
[["qbar", "qbar"], ["omegaN", "omega_n"], ["BW", "BW"], ["Kq", "K_q"],
 ["Ka", "K_a"], ["kAlpha", "k_alpha"], ["kInt", "k_i"],
 ["cn", "cn"], ["cma", "cma"], ["cmd", "cmd"]].forEach(([a, b]) => {
  gWorst = Math.max(gWorst, Math.abs(g[a] - gRef[b]) / Math.max(Math.abs(gRef[b]), 1e-12));
});
report("design-point gains (relative)", gWorst, 1e-6);
console.log(`      qbar=${g.qbar.toFixed(1)} wn=${g.omegaN.toFixed(4)} BW=${g.BW.toFixed(4)} Kq=${g.Kq.toFixed(6)}`);

// ---- 3. step test ----------------------------------------------------------
const cfgStep = { ...cfg, stepAccel: [0, 50, 0], tEnd: 3.0 };
const rs = GNC.simulate(cfgStep, aero, { dispersions: false, seed: 3, probeEvery: 50 });
let sWorst = 0, rows = "", nCmp = 0;
for (const [t, ref] of Object.entries(REF.step)) {
  const p = rs.probe.find((q) => Math.abs(q.t - Number(t)) < 1e-9);
  if (!p) continue;
  nCmp++;
  const dv = Math.abs(p.aY - ref) / Math.max(Math.abs(ref), 1e-6);
  sWorst = Math.max(sWorst, dv);
  if (Math.abs(Number(t) * 10 % 5) < 1e-9)
    rows += `      t=${t}s  js ${p.aY.toFixed(4)}  py ${ref.toFixed(4)}  beta ${p.betaDeg.toFixed(2)}\n`;
}
console.log(`      compared ${nCmp} probe samples`);
report("step test a_y (relative)", sWorst, 1e-6);
process.stdout.write(rows);

// ---- 4. ideal engagement ---------------------------------------------------
const cfgIdeal = { ...cfg, sigmaLosDegS: 0.0, tEnd: 12.0, stepAccel: null };
const ri = GNC.simulate(cfgIdeal, aero, { dispersions: false, seed: 7 });
const missIdeal = ri.miss[0], tClose = ri.tClose[0];
const devMiss = Math.abs(missIdeal - REF.ideal.miss_m) / REF.ideal.miss_m;
const devT = Math.abs(tClose - REF.ideal.t_close_s) / REF.ideal.t_close_s;
console.log(`      ideal miss ${missIdeal.toFixed(4)} m (py ${REF.ideal.miss_m.toFixed(4)}), t_close ${tClose.toFixed(2)} s (py ${REF.ideal.t_close_s.toFixed(3)})`);
report("ideal miss (relative)", devMiss, 1e-4);
report("ideal t_close (relative)", devT, 1e-6);

// ---- 5. control mixing (audit §3.6, F-04) ----------------------------------
const mp = GNC.mix("cruciform_plus", 5, 0, 0, 20).d;
const mr = GNC.mix("cruciform_plus", 0, 0, 2, 20).d;
const mx = GNC.mix("x_config", 5, 0, 0, 20).d;
report("'+' pure pitch -> fins 2,4 = 0", Math.max(Math.abs(mp[1]), Math.abs(mp[3])), 1e-12);
report("'+' pure roll -> all fins equal", Math.max(...mr.map((x) => Math.abs(x - 2))), 1e-12);
report("'x' pure pitch -> all four fins move", Math.min(...mx.map(Math.abs)) > 1e-6 ? 0 : 1, 0);

// ---- 6. roll channel -------------------------------------------------------
const rollCfg = { ...cfg, finSpan: GEO.span, finConfig: "cruciform_plus", stepAccel: [0, 10, 0], tEnd: 1.0 };
const rz = GNC.simulate(rollCfg, aero, { dispersions: false, seed: 3, probeEvery: 20 });
const pZero = Math.abs(rz.probe[rz.probe.length - 1].p);
const rr = GNC.simulate({ ...rollCfg, rollCmdDeg: 2.0 }, aero, { dispersions: false, seed: 3, probeEvery: 20 });
const pRoll = rr.probe[rr.probe.length - 1].p;
report("no roll command -> no roll rate", pZero, 1e-12);
report("roll command -> positive roll rate", pRoll > 1 ? 0 : 1, 0);
console.log(`      roll rate ${pRoll.toFixed(1)} rad/s at a 2 deg common fin deflection`);

// ---- 7. the lag advice must point the same way the score does ---------------
// Regression guard for a real defect: the advice once solved the linear form
// instead of arctan, and a bandwidth fix can be inverted by a single character.
// Both numbers the sentence offers are solved here against arctan(omega*tau).
const ST = { ...GEO, v0: 500, h0: 5000, aMax: 120, tau: 0.015, guidHz: 50 };
const RATE = GNC.rate(ST);
const lagItem = RATE.items.find((it) => it.key === "lag");
if (!lagItem || !lagItem.fix) {
  report("lag advice present at the reference point", 1, 0);
} else {
  const txt = lagItem.fix.text;
  const tauFix = +(txt.match(/τ ≤ ([0-9.]+) s/)[1]);
  const bwFix = +(txt.match(/bandwidth to ([0-9.]+) rad\/s/)[1]);
  const lagAt = (bwX, tauX) => Math.atan(bwX * tauX) * 180 / Math.PI;
  report("advice: τ choice meets 10 deg", Math.max(0, lagAt(RATE.derived.BW, tauFix) - 10.2), 0);
  report("advice: bandwidth choice meets 10 deg", Math.max(0, lagAt(bwFix, ST.tau) - 10.2), 0);
  report("advice: bandwidth is a ceiling, not a floor", /reduce loop bandwidth to/.test(txt) ? 0 : 1, 0);
  report("advice: no '≥' in the lag sentence", txt.includes("≥") ? 1 : 0, 0);
  console.log(`      advice solved: τ ≤ ${tauFix} s (${lagAt(RATE.derived.BW, tauFix).toFixed(1)}°), ` +
              `BW ≤ ${bwFix} rad/s (${lagAt(bwFix, ST.tau).toFixed(1)}°)`);
}


// ---- 8. density check ------------------------------------------------------
console.log(`      implied density ${dg.density.toFixed(0)} kg/m3`);

console.log(fails === 0 ? "\nALL CHECKS PASSED" : `\n${fails} CHECK(S) FAILED`);
process.exit(fails === 0 ? 0 : 1);
