/* ============================================================================
   GNC STUDIO — numerical core
   A faithful port of the Phase-1 Python reference (aero_deck.py + sixdof.py).
   Everything is a function of the geometry the user types, so the model is
   general: no coefficient is hard-coded to the reference vehicle.

   Validation contract (see selfTest()): the deck must reproduce
   aero-deck-REF-BF-202.json to its stored precision, and the deterministic
   simulation must reproduce the Python step test and ideal miss.
   ============================================================================ */

const GNC = (() => {
  "use strict";

  // ---- atmosphere -----------------------------------------------------------
  const T0 = 288.15, LAPSE = 0.0065, RHO0 = 1.225, EXP_P = 9.80665 / (0.0065 * 287.05287),   // p/p0 exponent; density uses EXP_P - 1
        R_SPEC = 287.05287, G0 = 9.80665, GAMMA = 1.4;

  function isa(hIn) {
    const h = Math.min(Math.max(hIn, 0), 20000);
    const Tt = T0 - LAPSE * h;
    const rhoT = RHO0 * Math.pow(Tt / T0, EXP_P - 1);
    const rho11 = RHO0 * Math.pow(216.65 / T0, EXP_P - 1);
    const rhoS = rho11 * Math.exp(-G0 * (h - 11000) / (R_SPEC * 216.65));
    const T = h <= 11000 ? Tt : 216.65;
    const rho = h <= 11000 ? rhoT : rhoS;
    return { T, rho, a: Math.sqrt(GAMMA * R_SPEC * T) };
  }

  // ---- geometry -> derived quantities --------------------------------------
  const C_NA_BODY = 2.0, K_WB = 1.05, K_FIN = 1.0;
  const C_MQ = -12.0, C_LP = -2.0;
  const C_BASE_FRICTION = 0.22, C_WAVE_SLOPE = 0.13, M_CRIT = 0.88;
  const CAP_SUB = 1.50, CAP_SUP = 2.00, M_BLEND_LO = 0.90, M_BLEND_HI = 1.30;
  const MACH_GRID = Array.from({ length: 75 }, (_, i) => +(0.30 + 0.05 * i).toFixed(2));

  function deriveGeometry(g) {
    const S_ref = Math.PI * g.d * g.d / 4;
    const S_fin = 0.5 * (g.root + g.tip) * g.span;
    const AR = g.span * g.span / Math.max(S_fin, 1e-9);
    return {
      S_ref, S_fin, AR,
      totalSpan: g.d + 2 * g.span,
      areaRatio: S_fin / S_ref,
      arm: g.xFin - g.xCg,
      d: g.d, L: g.L, nFin: g.nFin,
      fineness: g.L / g.d,
      volume: S_ref * g.L,
      density: g.mass / (S_ref * g.L),
    };
  }

  function finSlope(m, dg) {
    const ratio = dg.areaRatio * K_WB * K_FIN;
    const ar = dg.AR;
    const incomp = 2 * Math.PI * ar / (ar + 2);
    const mc = Math.min(m, 0.999);
    const sub = incomp * Math.min(1 / Math.sqrt(Math.max(1 - mc * mc, 1e-9)), CAP_SUB);
    const beta = Math.sqrt(Math.max(m * m - 1, 1e-9));
    const sup = Math.min(4 / beta, incomp * CAP_SUP);
    let slope;
    if (m <= M_BLEND_LO) slope = sub;
    else if (m >= M_BLEND_HI) slope = sup;
    else {
      const t = (m - M_BLEND_LO) / (M_BLEND_HI - M_BLEND_LO);
      const w = t * t * (3 - 2 * t);
      slope = (1 - w) * sub + w * sup;
    }
    return 2 * slope * ratio;
  }

  function axialForce(m) {
    if (m <= M_CRIT) return C_BASE_FRICTION;
    return C_BASE_FRICTION + C_WAVE_SLOPE * Math.pow(m - M_CRIT, 0.8);
  }

  const r4 = (x) => Math.round(x * 1e4) / 1e4;
  const r3 = (x) => Math.round(x * 1e3) / 1e3;

  function buildDeck(g) {
    const dg = deriveGeometry(g);
    const xBodyAc = 0.45 * g.L;
    const rows = [];
    for (const m of MACH_GRID) {
      const cnFin = finSlope(m, dg);
      const cn = C_NA_BODY + cnFin;
      const xAc = (C_NA_BODY * xBodyAc + cnFin * g.xFin) / cn;
      const sm = (xAc - g.xCg) / g.d;
      const cma = -cn * sm;
      const cnd = cnFin * 0.90 * K_FIN;
      const cmd = -cnd * dg.arm / g.d;
      rows.push({
        M: m,
        cn: r4(cn),
        ca: r4(axialForce(m)),
        cma: r4(cma),
        cmd: r4(cmd),
        cnd: r4(cnd),
        xAc: r4(xAc),
        sm: r3(sm),
        transonic: m >= M_BLEND_LO && m <= M_BLEND_HI,
      });
    }
    return { rows, dg };
  }

  // linear interpolation with clamping, matching numpy.interp
  function interp(xs, ys, x) {
    if (x <= xs[0]) return ys[0];
    if (x >= xs[ys.length - 1]) return ys[ys.length - 1];
    let i = 1;
    while (i < xs.length && xs[i] < x) i++;
    const t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
    return ys[i - 1] + t * (ys[i] - ys[i - 1]);
  }

  function makeAero(deck) {
    const ms = deck.rows.map((r) => r.M);
    const cn = deck.rows.map((r) => r.cn);
    const ca = deck.rows.map((r) => r.ca);
    const cma = deck.rows.map((r) => r.cma);
    const cmd = deck.rows.map((r) => Math.abs(r.cmd));
    const cnd = deck.rows.map((r) => r.cnd);
    return (m) => ({
      cn: interp(ms, cn, m),
      ca: interp(ms, ca, m),
      cma: interp(ms, cma, m),
      cmd: interp(ms, cmd, m),
      cnd: interp(ms, cnd, m),
    });
  }

  // ---- design-point gains --------------------------------------------------
  // ---- control mixing (audit §3.6, F-04) ----------------------------------
  // '+' layout: pitch on the vertical pair, yaw on the horizontal pair, roll
  // common to all four in the same sense. Clipping is per fin, after mixing.
  function mix(finConfig, dp, dy, dr, dmax) {
    let d;
    if (finConfig === "x_config") {
      const s2 = 1 / Math.SQRT2;
      d = [s2 * (dp + dy) + dr, s2 * (dp - dy) + dr, s2 * (-dp - dy) + dr, s2 * (-dp + dy) + dr];
    } else {
      d = [dp + dr, dy + dr, -dp + dr, -dy + dr];
    }
    return { d, clipped: d.map((x) => Math.min(Math.max(x, -dmax), dmax)) };
  }

  function gains(cfg, deck) {
    const { rho, a } = isa(cfg.h0);
    const qbar = 0.5 * rho * cfg.v0 * cfg.v0;
    const m = cfg.mass * (1 - 0.5 * cfg.propFraction);
    const c = deck(cfg.v0 / a);
    const wn = Math.sqrt(qbar * cfg.S_ref * cfg.d * Math.abs(c.cma) / cfg.Iyy);
    const bw = 1.5 * wn;
    const Kq = 2 * cfg.zeta * wn * cfg.Iyy / (qbar * cfg.S_ref * cfg.d * Math.abs(c.cmd));
    const Ka = m / (qbar * cfg.S_ref * c.cn);
    const kAlpha = 0.30 * bw;
    return {
      qbar, mach: cfg.v0 / a, omegaN: wn, BW: bw, Kq, Ka, Kacc: 0.30 * bw * Ka,
      kAlpha, kInt: 0.40 * kAlpha,
      cn: c.cn, cma: c.cma, cmd: c.cmd, cnd: c.cnd, ca: c.ca,
      aSound: a, rho,
      actLagRad: bw * cfg.tauAct,
      actLagDeg: Math.atan(bw * cfg.tauAct) * 180 / Math.PI,   // phase lag, not the angle whose tangent it is
    };
  }

  // ---- deterministic RNG ---------------------------------------------------
  function mulberry32(seed) {
    let a = seed >>> 0;
    return () => {
      a |= 0; a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function gaussGen(rand) {
    let spare = null;
    return () => {
      if (spare !== null) { const s = spare; spare = null; return s; }
      let u = 0, v = 0;
      while (u === 0) u = rand();
      while (v === 0) v = rand();
      const r = Math.sqrt(-2 * Math.log(u));
      spare = r * Math.sin(2 * Math.PI * v);
      return r * Math.cos(2 * Math.PI * v);
    };
  }

  // ---- 6-DoF simulation ----------------------------------------------------
  function simulate(cfg, deckFn, opts = {}) {
    const n = opts.nRuns || 1;
    const seed = opts.seed === undefined ? 0 : opts.seed;
    const dispOn = opts.dispersions !== false;
    const probeEvery = opts.probeEvery === undefined ? 50 : opts.probeEvery;
    const hist = opts.history !== false;

    const g = gains(cfg, deckFn);
    const rng = mulberry32(seed);
    const gn = gaussGen(rng);
    const dsz = cfg.disp || {};
    const D = (k) => (dispOn ? (dsz[k] || 0) : 0);

    const dt = cfg.dt;
    const nSteps = Math.round(cfg.tEnd / dt);
    const dmax = cfg.deltaMaxDeg * Math.PI / 180;
    const drate = cfg.deltaRateMaxDeg * Math.PI / 180;
    // roll moment arm: spanwise station of the fin centre of pressure, at
    // mid-span from the body surface (L0 assumption, from the entered geometry)
    const rRoll = cfg.finSpan > 0 ? 0.5 * cfg.d + 0.5 * cfg.finSpan : 0;
    const drCmd = (cfg.rollCmdDeg || 0) * Math.PI / 180;

    const st = [];
    for (let i = 0; i < n; i++) {
      const mScale = 1 + D("mass") * gn();
      const cnScale = 1 + D("cn") * gn();
      const caScale = 1 + D("ca") * gn();
      const thScale = 1 + D("thrust") * gn();
      const tau = cfg.tauAct * (1 + D("tau") * gn());
      const gainScale = 1 + D("gain") * gn();
      const attErr = (D("att_deg") * Math.PI / 180) * gn();
      const misalign = Math.abs(D("misalign_m") * gn());

      const m0 = cfg.mass * mScale;
      const mdotRaw = cfg.thrust * thScale / (cfg.isp * G0);
      const mdot = Math.min(mdotRaw, m0 * cfg.propFraction);
      const burnTime = mdot > 1e-12 ? (cfg.propFraction * m0) / mdot : Infinity;

      const fpa = cfg.fpa0Deg * Math.PI / 180;
      const theta = Math.atan2(Math.sin(fpa), Math.cos(fpa)) + attErr;
      st.push({
        m0, m: m0, mdot: mdot > 1e-12 ? mdot : 0, cnScale, caScale, thScale, tau, gainScale, burnTime, misalign,
        pos: [0, 0, -cfg.h0],
        vel: [cfg.v0 * Math.cos(fpa), 0, -cfg.v0 * Math.sin(fpa)],
        q: [Math.cos(theta / 2), 0, Math.sin(theta / 2), 0],
        om: [0, 0, 0],
        delta: [0, 0, 0, 0],
        intA: 0, intB: 0,
        miss: Infinity, tClose: 0, satCount: 0, ctrlCount: 0,
        tgt: [...cfg.tgtPos0],
      });
    }

    // ---- three optional controller switches (Phase-3 fixes, default OFF so the
    // default path still reproduces the verified reference bit for bit) --------
    const kq0 = g.Kq * cfg.bwScale;
    const kAlpha = g.kAlpha * cfg.bwScale;
    const kInt = g.kInt * cfg.bwScale * (cfg.kiMult || 1);
    const Ka0 = g.Ka;
    const schedOn = !!cfg.gainSchedule;
    const etaOn = !!cfg.etaFF;
    const clip = (x, lo, hi) => Math.min(Math.max(x, lo), hi);

    const probes = [];
    let aCmd = [0, 0, 0];
    let tgoNow = NaN, VcNow = NaN;

    for (let step = 0; step < nSteps; step++) {
      const t = step * dt;
      const tgtV = [
        cfg.tgtVel0[0] + cfg.tgtAcc[0] * t,
        cfg.tgtVel0[1] + cfg.tgtAcc[1] * t,
        cfg.tgtVel0[2] + cfg.tgtAcc[2] * t,
      ];

      for (let i = 0; i < n; i++) {
        const s = st[i];
        const R = dcm(s.q);
        const RT = transpose(R);

        const h = -s.pos[2];
        const atm = isa(h);
        const V = Math.max(Math.hypot(s.vel[0], s.vel[1], s.vel[2]), 1);
        const mach = V / atm.a;
        const qbar = 0.5 * atm.rho * V * V;
        const c = deckFn(mach);

        const cnA = c.cn * s.cnScale;
        const cmA = c.cma * s.cnScale;

        const vb = mv(RT, s.vel);
        const alpha = Math.atan2(vb[2], vb[0]);
        const beta = Math.asin(Math.min(Math.max(vb[1] / V, -0.99), 0.99));

        const dp = 0.5 * (s.delta[0] - s.delta[2]);
        const dy = 0.5 * (s.delta[1] - s.delta[3]);

        const S = cfg.S_ref, d = cfg.d;
        let Fx = -qbar * S * c.ca * s.caScale;
        const Fy = -qbar * S * cnA * beta - qbar * S * c.cnd * dy;
        const Fz = -qbar * S * cnA * alpha + qbar * S * c.cnd * dp;
        const thrustNow = t < s.burnTime ? cfg.thrust * s.thScale : 0;
        Fx += thrustNow;
        // F-12: one mass for forces, accelerometer and gains. With massDynamics off
        // this is the take-off mass and the reference path is reproduced exactly.
        s.m = cfg.massDynamics
          ? Math.max(s.m0 - s.mdot * Math.min(t, s.burnTime), s.m0 * (1 - cfg.propFraction))
          : s.m0;

        const damp = qbar * S * d * d / (2 * V);
        const My = qbar * S * d * cmA * alpha + qbar * S * d * c.cmd * dp + damp * C_MQ * s.om[1];
        const Mz = -qbar * S * d * cmA * beta + qbar * S * d * c.cmd * dy + damp * C_MQ * s.om[2];
        // roll: each fin carries half of the pair force the deck's C_N_delta
        // describes, so all four give 2*qbar*S_ref*C_N_delta*dr at rRoll
        const drAct = 0.25 * (s.delta[0] + s.delta[1] + s.delta[2] + s.delta[3]);
        const Mx = damp * C_LP * s.om[0]
          + (rRoll > 0 ? 2 * qbar * S * c.cnd * drAct * rRoll : 0);

        const F = [Fx, Fy, Fz], M = [Mx, My, Mz];
        const ab = F.map((x) => x / s.m);
        const aw = mv(R, ab);
        aw[2] += G0;

        s.vel = [s.vel[0] + dt * aw[0], s.vel[1] + dt * aw[1], s.vel[2] + dt * aw[2]];
        s.pos = [s.pos[0] + dt * s.vel[0], s.pos[1] + dt * s.vel[1], s.pos[2] + dt * s.vel[2]];

        const Iw = [cfg.Ixx * s.om[0], cfg.Iyy * s.om[1], cfg.Iyy * s.om[2]];
        const gyro = cross(s.om, Iw);
        const omdot = [
          (M[0] - gyro[0]) / cfg.Ixx,
          (M[1] - gyro[1]) / cfg.Iyy,
          (M[2] - gyro[2]) / cfg.Iyy,
        ];
        s.om = [s.om[0] + dt * omdot[0], s.om[1] + dt * omdot[1], s.om[2] + dt * omdot[2]];
        s.q = normalize(qstep(s.q, s.om, dt));

        // target: position integrated with the same velocity history
        s.tgt = [
          s.tgt[0] + dt * tgtV[0],
          s.tgt[1] + dt * tgtV[1],
          s.tgt[2] + dt * tgtV[2],
        ];

        // ---- guidance (100 Hz) ----
        if (step % cfg.guidDiv === 0) {
          const r = [s.tgt[0] - s.pos[0], s.tgt[1] - s.pos[1], s.tgt[2] - s.pos[2]];
          const Rn = Math.max(Math.hypot(r[0], r[1], r[2]), 1e-6);
          const vrel = [tgtV[0] - s.vel[0], tgtV[1] - s.vel[1], tgtV[2] - s.vel[2]];
          const Vc = -dot(r, vrel) / Rn;
          const rhat = [r[0] / Rn, r[1] / Rn, r[2] / Rn];
          const vr = dot(vrel, rhat);
          const vperp = [vrel[0] - vr * rhat[0], vrel[1] - vr * rhat[1], vrel[2] - vr * rhat[2]];
          const lamDot = [vperp[0] / Rn, vperp[1] / Rn, vperp[2] / Rn];
          const sig = cfg.sigmaLosDegS * Math.PI / 180;
          const lamMeas = [
            lamDot[0],   // along-LOS axis carries no seeker noise (the two lateral axes do)
            lamDot[1] + sig * gn(),
            lamDot[2] + sig * gn(),
          ];
          let ac = [
            cfg.navRatio * Math.max(Vc, 0) * lamMeas[0],
            cfg.navRatio * Math.max(Vc, 0) * lamMeas[1],
            cfg.navRatio * Math.max(Vc, 0) * lamMeas[2],
          ];
          if (cfg.law === "APN") {
            const at = cfg.tgtAcc;
            const atr = dot(at, rhat);
            const aTPerp = [at[0] - atr * rhat[0], at[1] - atr * rhat[1], at[2] - atr * rhat[2]];
            ac = [
              ac[0] + 0.5 * cfg.navRatio * aTPerp[0],
              ac[1] + 0.5 * cfg.navRatio * aTPerp[1],
              ac[2] + 0.5 * cfg.navRatio * aTPerp[2],
            ];
          }
          const mag = Math.hypot(ac[0], ac[1], ac[2]);
          if (mag > cfg.aMax) {
            const k = cfg.aMax / mag;
            ac = [ac[0] * k, ac[1] * k, ac[2] * k];
          }
          tgoNow = Rn / Math.max(Vc, 1e-6);
          VcNow = Vc;
          if (cfg.stepAccel) ac = [...cfg.stepAccel];
          aCmd = ac;
        }

        // ---- autopilot (500 Hz) ----
        s.ctrlCount++;
        const Rc = dcm(s.q);
        const RTc = transpose(Rc);
        const aDes = mv(RTc, aCmd);
        const gBody = mv(RTc, [0, 0, G0]);
        const aReq = [aDes[0] - gBody[0], aDes[1] - gBody[1], aDes[2] - gBody[2]];
        const aMeas = [0, Fy / s.m, Fz / s.m];

        const corr = [0.30 * (aReq[0] - aMeas[0]), 0.30 * (aReq[1] - aMeas[1]), 0.30 * (aReq[2] - aMeas[2])];

        // (1) gain schedule — recompute the incidence and rate gains from the live
        // qbar and Mach instead of freezing them at the design point
        let Ka = Ka0, kqNow = kq0;
        if (schedOn) {
          const KaLive = s.m / (qbar * cfg.S_ref * c.cn);
          const wnLive = Math.sqrt(qbar * cfg.S_ref * cfg.d * Math.abs(c.cma) / cfg.Iyy);
          const KqLive = 2 * cfg.zeta * wnLive * cfg.Iyy / (qbar * cfg.S_ref * cfg.d * c.cmd);
          Ka = clip(KaLive, 0.2 * Ka0, 5 * Ka0);
          kqNow = clip(KqLive, 0.2 * kq0, 5 * kq0);
        }
        // (2) trim feedforward — divide the incidence inversion by the live eta,
        // the fraction of the fin's lift that survives the body's destabilising moment
        let etaNow = 1;
        if (etaOn) {
          etaNow = clip(1 + c.cnd * c.cma / (c.cmd * c.cn), 0.15, 1.5);
        }
        const eScale = 1 / etaNow;
        const alphaCmd = -Ka * (aReq[2] + corr[2]) * eScale;
        const betaCmd = -Ka * (aReq[1] + corr[1]) * eScale;
        const errA = alphaCmd - alpha;
        const errB = betaCmd - beta;
        s.intA = Math.min(Math.max(s.intA + dt * errA, -0.6), 0.6);
        s.intB = Math.min(Math.max(s.intB + dt * errB, -0.6), 0.6);

        const qCmd = kAlpha * errA + kInt * s.intA;
        const rCmd = -kAlpha * errB - kInt * s.intB;
        let dpCmd = kqNow * s.gainScale * (qCmd - s.om[1]);
        let dyCmd = kqNow * s.gainScale * (rCmd - s.om[2]);

        if (Math.abs(dpCmd) > dmax || Math.abs(dyCmd) > dmax) s.satCount++;
        const cmd4 = mix(cfg.finConfig || "cruciform_plus", dpCmd, dyCmd, drCmd, dmax).clipped;
        let ddel = [0, 0, 0, 0];
        for (let k = 0; k < 4; k++) {
          let dd = (cmd4[k] - s.delta[k]) / s.tau;
          ddel[k] = Math.min(Math.max(dd, -drate), drate);
        }
        s.delta = s.delta.map((x, k) => Math.min(Math.max(x + dt * ddel[k], -dmax), dmax));

        // ---- miss tracking ----
        const rn = Math.hypot(s.tgt[0] - s.pos[0], s.tgt[1] - s.pos[1], s.tgt[2] - s.pos[2]);
        if (rn < s.miss) { s.miss = rn; s.tClose = t; }

        if (hist && step % probeEvery === 0) {
          if (!probes[i]) probes[i] = [];
          probes[i].push({
            t, range: rn,
            aY: aMeas[1], aZ: aMeas[2],
            aYreq: aReq[1], aZreq: aReq[2],
            alphaDeg: alpha * 180 / Math.PI, betaDeg: beta * 180 / Math.PI,
            q: s.om[1], r: s.om[2], p: s.om[0],
            dpDeg: dp * 180 / Math.PI, dyDeg: dy * 180 / Math.PI,
            mach, tgo: tgoNow, mass: s.m,
          });
        }
      }
    }

    return {
      gains: g,
      probe: probes[0] || [],
      probes,
      miss: st.map((s) => s.miss),
      tClose: st.map((s) => s.tClose),
      satFrac: st.map((s) => s.ctrlCount ? s.satCount / s.ctrlCount : 0),
    };
  }

  // ---- small linear algebra -------------------------------------------------
  function dcm(q) {
    const [w, x, y, z] = q;
    return [
      [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
      [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
      [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ];
  }
  const transpose = (A) => [
    [A[0][0], A[1][0], A[2][0]],
    [A[0][1], A[1][1], A[2][1]],
    [A[0][2], A[1][2], A[2][2]],
  ];
  const mv = (A, v) => [
    A[0][0] * v[0] + A[0][1] * v[1] + A[0][2] * v[2],
    A[1][0] * v[0] + A[1][1] * v[1] + A[1][2] * v[2],
    A[2][0] * v[0] + A[2][1] * v[1] + A[2][2] * v[2],
  ];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];
  function normalize(q) {
    const n = Math.hypot(q[0], q[1], q[2], q[3]);
    return [q[0] / n, q[1] / n, q[2] / n, q[3] / n];
  }
  function qstep(q, om, dt) {
    const [w, x, y, z] = q;
    const [wx, wy, wz] = om;
    return [
      w + dt * 0.5 * (-x * wx - y * wy - z * wz),
      x + dt * 0.5 * (w * wx + y * wz - z * wy),
      y + dt * 0.5 * (w * wy + z * wx - x * wz),
      z + dt * 0.5 * (w * wz + x * wy - y * wx),
    ];
  }

  // ---- statistics ----------------------------------------------------------
  function quantile(arr, p) {
    const a = [...arr].sort((x, y) => x - y);
    if (!a.length) return NaN;
    const i = (a.length - 1) * p;
    const lo = Math.floor(i), hi = Math.ceil(i);
    return lo === hi ? a[lo] : a[lo] + (a[hi] - a[lo]) * (i - lo);
  }
  function stats(miss) {
    const m = miss.filter((x) => Number.isFinite(x));
    const cep = quantile(m, 0.5);
    const rms = Math.sqrt(m.reduce((s, x) => s + x * x, 0) / m.length / 2);
    return {
      n: m.length, cep, mean: m.reduce((s, x) => s + x, 0) / m.length,
      gauss: 1.1774 * rms, p95: quantile(m, 0.95), max: Math.max(...m),
    };
  }


  // ---- design rating --------------------------------------------------------
  // A pure function of geometry and flight condition: no simulation, so it can run
  // on every keystroke. Every criterion is a piecewise-linear tent whose corners
  // are engineering limits, so a reader can reconstruct the score by hand. Each
  // weak criterion carries the numeric move that recovers its points -- the rater
  // is an instruction, not a grade.
  const tent = (x, z0, a0, a1, z1) => {
    if (!(x > z0) || !(x < z1)) return 0;
    if (x >= a0 && x <= a1) return 100;
    if (x < a0) return 100 * (x - z0) / (a0 - z0);
    return 100 * (z1 - x) / (z1 - a1);
  };
  const inc = (x, bad, good) => Math.max(0, Math.min(100, 100 * (x - bad) / (good - bad)));
  const dec = (x, good, bad) => Math.max(0, Math.min(100, 100 * (bad - x) / (bad - good)));

  function rate(st) {
    const geo = { d: st.d, L: st.L, nose: st.nose, xCg: st.xCg, xFin: st.xFin,
                  root: st.root, tip: st.tip, span: st.span, nFin: st.nFin,
                  mass: st.mass, Iyy: st.Iyy, Ixx: st.Ixx };
    const dg = deriveGeometry(geo);
    const deck = buildDeck(geo);
    const aero = makeAero(deck);
    const cfg = { mass: st.mass, propFraction: 0, thrust: 0, S_ref: dg.S_ref, d: st.d,
                  Iyy: st.Iyy, Ixx: st.Ixx, h0: st.h0, v0: st.v0, zeta: 0.70 };
    const g = gains(cfg, aero);
    const row = deck.rows.reduce((a, b) => Math.abs(b.M - g.mach) < Math.abs(a.M - g.mach) ? b : a);

    const sm = row.sm;
    const lCal = dg.arm / dg.d;                 // moment arm in calibers
    const eta = 1 - sm / Math.max(lCal, 1e-6);
    const alphaNeed = (st.mass * st.aMax / (g.qbar * dg.S_ref * row.cn)) * 180 / Math.PI;
    const lagDeg = Math.atan(g.BW * st.tau) * 180 / Math.PI;   // phase lag, not the angle whose tangent it is
    const rho = dg.density;
    const areaPanel = dg.areaRatio;            // exposed area of one panel / S_ref
    const fineness = dg.fineness;
    const hzPerRad = st.guidHz / (g.BW / (2 * Math.PI));
    // distance to the reduced-confidence band of Table 5.1, not to M 1.0:
    // inside 0.90-1.30 the slope is an interpolation, outside it is a capped law
    const BAND_LO = 0.90, BAND_HI = 1.30, BAND_CLEAR = 0.25;
    const machGap = g.mach < BAND_LO ? BAND_LO - g.mach : (g.mach > BAND_HI ? g.mach - BAND_HI : 0);

    const items = [];
    const push = (key, label, val, unit, score, weight, why, fix) =>
      items.push({ key, label, val, unit, score, weight, why, fix });

    // 1 static margin
    push("sm", "Static margin", sm.toFixed(2), "cal", tent(sm, 0.05, 1.0, 1.6, 3.2), 16,
      "Neutral below about 1 cal and the first gust wins; above 1.6 the tail is fighting the body and agility is gone.",
      sm < 1.0
        ? { text: `Move the CG forward ${((1.0 - sm) * st.d).toFixed(3)} m (to x = ${(st.xCg - (1.0 - sm) * st.d).toFixed(3)} m).`, target: 1.0 }
        : sm > 1.6
        ? { text: `Move the CG aft ${((sm - 1.6) * st.d).toFixed(3)} m, or shrink the fin span.`, target: 1.6 }
        : null);

    // 2 trim efficiency
    const etaT = Math.max(0, Math.min(1, eta));
    push("eta", "Trim efficiency η", etaT.toFixed(2), "net / gross", tent(etaT, 0.12, 0.50, 1.0, 1.05), 14,
      "η is the fraction of the fin's lift left after it cancels the body's destabilising moment. Low η means the fin works and the vehicle does not turn.",
      etaT < 0.5
        ? { text: `Lengthen the moment arm from ${lCal.toFixed(2)} to ${(sm / 0.5).toFixed(2)} cal — move the fin aft ${((sm / 0.5) * st.d - dg.arm).toFixed(3)} m — or reduce the static margin.`, target: 0.5 }
        : null);

    // 3 control authority
    push("alpha", "Incidence for a_max", alphaNeed.toFixed(1), "deg", dec(alphaNeed, 12, 26), 14,
      "The angle of attack the fin must hold to reach the declared acceleration limit. Past about 15° the linear derivative is a fiction; past 26° the structure is the limit.",
      alphaNeed > 12
        ? { text: `Either cut the declared limit to ${(st.aMax * 12 / Math.max(alphaNeed, 1e-6)).toFixed(0)} m/s², or raise q̄ (more speed / lower altitude), or enlarge the reference area.`, target: 12 }
        : null);

    // 4 actuator bandwidth
    push("lag", "Actuator lag at BW", lagDeg.toFixed(1), "deg", dec(lagDeg, 10, 35), 12,
      "Phase the servo steals at the loop's own bandwidth. Above roughly 20° the loop is flying the actuator, not the airframe.",
      lagDeg > 10
        ? { text: `Use a servo with τ ≤ ${(Math.tan(10 * Math.PI / 180) / g.BW).toFixed(4)} s, or reduce loop bandwidth to ${(Math.tan(10 * Math.PI / 180) / st.tau).toFixed(1)} rad/s (arctan convention, matching the score).`, target: 10 }
        : null);

    // 5 mass plausibility
    push("rho", "Implied mean density", rho.toFixed(0), "kg/m³", tent(rho, 80, 350, 2000, 6000), 12,
      "Mass divided by the volume the geometry encloses. Real airframes sit at 350–2000; a solid aluminium section is 2700, and beyond that you are describing something that cannot be built.",
      (rho < 300 || rho > 2400)
        ? { text: `For this ${(dg.volume * 1000).toFixed(0)} L envelope, a plausible mass is ${(350 * dg.volume).toFixed(0)}–${(2000 * dg.volume).toFixed(0)} kg; solid aluminium would be ${(2700 * dg.volume).toFixed(0)} kg.`, target: 1100 }
        : null);

    // 6 fin area
    push("area", "Fin area / S_ref", areaPanel.toFixed(2), "per panel", tent(areaPanel, 0.25, 0.60, 2.20, 4.00), 8,
      "Too little fin and C_Nδ never buys authority; too much and the hinge moment and drag own the design.",
      areaPanel < 0.60
        ? { text: `Raise the exposed span to ${(2 * (1.0 * dg.S_ref) / (st.root + st.tip)).toFixed(3)} m to reach 1.0 × S_ref per panel.`, target: 1.0 }
        : areaPanel > 2.20
        ? { text: `Reduce span or chord until one panel is about 1.6 × S_ref.`, target: 1.6 }
        : null);

    // 7 fineness
    push("fine", "Fineness L/d", fineness.toFixed(1), "—", tent(fineness, 5, 10, 18, 26), 8,
      "Short bodies are dominated by nose and base effects; very long ones by bending and drag.",
      (fineness < 10 || fineness > 18)
        ? { text: `A ${(10 * st.d).toFixed(2)}–${(18 * st.d).toFixed(2)} m body would sit in the conventional band for this diameter.`, target: 14 }
        : null);

    // 8 guidance rate against loop bandwidth
    push("hz", "Update rate / loop BW", hzPerRad.toFixed(1), "samples per rad", inc(hzPerRad, 2, 8), 8,
      "A digital loop needs several guidance samples inside one radian of its own bandwidth. Below about 3 the update rate itself becomes part of the dynamics.",
      hzPerRad < 8
        ? { text: `Raise the guidance rate to ${Math.ceil(8 * g.BW / (2 * Math.PI))} Hz.`, target: 8 }
        : null);

    // 9 transonic exposure
    push("mach", "Margin outside M 0.90–1.30", machGap.toFixed(2), "Mach", Math.max(0, Math.min(100, 100 * machGap / BAND_CLEAR)), 8,
      "The analytic deck is a shape between M 0.90 and 1.30 (Table 5.1), not a value. Designing there means every downstream number inherits that uncertainty.",
      machGap < BAND_CLEAR
        ? { text: g.mach >= BAND_LO && g.mach <= BAND_HI
            ? `The design point sits inside the blend band. Move it to M ${BAND_HI.toFixed(2)} or above (≈ ${(st.v0 * BAND_HI / g.mach).toFixed(0)} m/s at this altitude), or accept the band as a range, not a point.`
            : `Push the design point ${BAND_CLEAR.toFixed(2)} Mach clear of the band: to M ${(g.mach < BAND_LO ? BAND_LO - BAND_CLEAR : BAND_HI + BAND_CLEAR).toFixed(2)} (≈ ${(st.v0 * (g.mach < BAND_LO ? BAND_LO - BAND_CLEAR : BAND_HI + BAND_CLEAR) / g.mach).toFixed(0)} m/s at this altitude).`, target: BAND_CLEAR }
        : null);

    const total = items.reduce((a, it) => a + it.weight * it.score / 100, 0);
    const grade = total >= 85 ? "A" : total >= 75 ? "B" : total >= 62 ? "C" : total >= 48 ? "D" : "F";
    const verdict =
      total >= 85 ? "Buildable and controllable as specified. The remaining points are refinement, not risk." :
      total >= 75 ? "Sound design with one or two identifiable weaknesses. Fix the top move and this is an A." :
      total >= 62 ? "Flyable, but a specific criterion is carrying the risk. The ranked moves below say which." :
      total >= 48 ? "Marginal. At least one criterion is outside the range where the linear model means anything." :
                    "Not a design yet — one or more limits are violated by a wide margin.";

    // ranked moves: points recoverable, biggest first
    const moves = items.filter((it) => it.fix && it.score < 100)
      .map((it) => ({ key: it.key, label: it.label, pts: it.weight * (100 - it.score) / 100, text: it.fix.text }))
      .sort((a, b) => b.pts - a.pts);

    // score versus CG station — the highest-leverage single knob, shown live
    const xs = [], ys = [];
    for (let k = 0; k <= 12; k++) {
      const dx = -0.4 + 0.8 * k / 12;
      const xc = st.xCg + dx;
      const smK = (st.xCg + sm * st.d - xc) / st.d;
      const etaK = 1 - smK / Math.max(lCal, 1e-6);
      let sc = 0;
      for (const it of items) {
        if (it.key === "sm") sc += it.weight * tent(smK, 0.05, 1.0, 1.6, 3.2) / 100;
        else if (it.key === "eta") sc += it.weight * tent(Math.max(0, Math.min(1, etaK)), 0.12, 0.50, 1.0, 1.05) / 100;
        else sc += it.weight * it.score / 100;
      }
      xs.push(+xc.toFixed(3)); ys.push(+sc.toFixed(1));
    }

    return { score: total, grade, verdict, items, moves, curve: { xs, ys, xNow: st.xCg },
             derived: { sm, eta: etaT, alphaNeed, lagDeg, rho, areaPanel, fineness, hzPerRad,
                        mach: g.mach, qbar: g.qbar, BW: g.BW, wn: g.omegaN, armCal: lCal,
                        volume: dg.volume } };
  }

  return {
    isa, deriveGeometry, buildDeck, makeAero, gains, mix, simulate, stats, quantile, rate,
    interp, MACH_GRID, CONST: { T0, G0, C_NA_BODY },
  };
})();

if (typeof module !== "undefined") module.exports = GNC;
