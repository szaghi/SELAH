<script setup lang="ts">
// I6 · Choose a scheme (SELAH issue #7, step 3.2; the approved mockup of step 3.1), interactive: say what the problem
// needs (SSP, order, a register budget, the wave and decay time steps, a split operator) and the schemes that meet
// every need come first, sorted by residual evaluations per step, then registers; the others follow with the first
// reason they fail. The bounds, SSP coefficients, orders, evaluations and the cheapest storage form of each scheme are
// facts.json's (derived from the library's prints and A5, checked by scripts/check_docs.py --facts). The state is
// plain refs with a default, so the server-rendered page shows the default selection complete; nothing reads `window`.
// The downwind SSP schemes (#16) need the caller's downwind residual F~: they fit only when "I can write a downwind
// residual" is set, and their C is then the one with F~ (facts.json sspDownwind).
// Colours from the theme tokens only (custom.css, .selah-infographic).
import { computed, ref, useId } from 'vue'
import { withBase } from 'vitepress'
import { cheapest, facts, fixed, groupOf, groups, num, schemes, word } from './util'

withDefaults(defineProps<{ tag?: string }>(), { tag: 'Choose a scheme' })

const id = useId()
interface Pick {
  n: string; family: string; g: string; ev: number | null; o: number; C: number; bi: number | null; br: number | null
  reg: number; form: string; split: boolean; note: string; err: number | null; amp: number | null; dw: number
}
// the implicit families (DIRK, IMEX) are not ranked here: a step bound by stability is the explicit schemes' question;
// they are listed below, with the families the picker does not rank
const ranked = schemes.filter((s) => !s.additiveOnly && s.family !== 'dirk' && s.family !== 'imex')
const picks: Pick[] = ranked.map((s) => {
  const best = cheapest(s)
  let note = ''
  if (s.family === 'leapfrog') {
    note = s.nu ? `RAW filter (ν = ${num(s.nu)}, α = ${num(s.alpha ?? 0)}): the computational mode damped by ` +
      `${num(1 - s.nu)} per step; amplitude order ${s.amplitudeOrder}` :
      `two-step: ${word(s.evaluations ?? 0)} evaluation per step after a start-up step; a constant dt`
  }
  return { n: s.name, family: facts.familyLabels[s.family], g: groupOf(s), ev: s.family === 'splitting' ? null : (s.evaluations ?? null),
    o: s.order, C: s.ssp ?? 0, dw: s.sspDownwind ?? 0, bi: s.family === 'splitting' ? null : (s.imag ?? 0),
    br: s.family === 'splitting' ? null : (s.real ?? 0), reg: best?.n ?? 0, form: best?.form.label ?? '',
    split: s.family === 'splitting', note, err: s.errorConstant ?? null,
    amp: s.internal ? (s.internal[best?.form.value ?? 'butcher'] ?? s.internal.butcher ?? null) : null }
})
const orders = [...new Set(picks.map((p) => p.o))].sort((a, b) => a - b)
const regMax = Math.max(...picks.map((p) => p.reg), ...ranked.flatMap((s) => Object.values(s.registers)))
const biMax = Math.ceil(Math.max(...picks.map((p) => p.bi ?? 0)))
const brMax = Math.ceil(Math.max(...picks.map((p) => p.br ?? 0)))

// the default selection, rendered on the server: order 2 or more, six registers, waves up to ωΔt = 1
const ssp = ref(false)
const ord = ref(2)
const reg = ref(6)
const bi = ref(1)
const br = ref(0)
const spl = ref(false)
const down = ref(false)

// the SSP coefficient a scheme gives: with F~ for a downwind scheme
const cOf = (p: Pick): number => (p.dw > 0 ? p.dw : p.C)

function why(p: Pick): string {
  if (p.split && !spl.value) return 'needs an operator that splits in two exact sub-flows'
  if (p.dw > 0 && !down.value) return 'needs your downwind residual F̃ on its stages of negative weight'
  if (p.o < ord.value) return `order ${p.o} < ${ord.value}`
  if (ssp.value && !(cOf(p) > 0)) return 'not SSP'
  if (p.reg > reg.value) return `needs ${p.reg} registers`
  if (p.bi !== null && p.bi < bi.value) return `imaginary-axis bound ${fixed(p.bi)} < ${fixed(bi.value, 1)}`
  if (p.br !== null && p.br < br.value) return `real-axis bound ${fixed(p.br)} < ${fixed(br.value, 1)}`
  return ''
}
const result = computed(() => {
  const fit: Pick[] = []
  const no: { p: Pick; reason: string }[] = []
  for (const p of picks) {
    const r = why(p)
    if (r) no.push({ p, reason: r })
    else fit.push(p)
  }
  // fewer evaluations first; at equal work the smaller principal error, then fewer registers
  fit.sort((a, b) => (a.ev ?? 0) - (b.ev ?? 0) || (a.err ?? Infinity) - (b.err ?? Infinity) || a.reg - b.reg)
  // by family, in the reading order of `groups`; within a family the order above
  const byGroup = <T,>(xs: T[], key: (x: T) => string) =>
    groups.map((gr) => ({ gr, items: xs.filter((x) => key(x) === gr.key) })).filter((x) => x.items.length)
  return { fit, no, fitGroups: byGroup(fit, (p) => p.g), noGroups: byGroup(no, (x) => x.p.g) }
})
// the families the picker cannot filter: their question is another one than a stability bound and a register budget
const others = [
  { label: 'Implicit multistep', what: 'am-<k>, abm-<k>, bdf-<k>; the Nordsieck form at a changing step and order',
    link: '/reference/schemes#the-implicit-multistep-schemes', why: 'stiff terms: an implicit stage, its solver yours' },
  { label: 'Diagonally implicit Runge–Kutta', what: 'backward-euler, gauss-1, trapezoid, alexander-2/3, crouzeix-3, kc-sdirk-3/43/5, hw-sdirk-43, kc-esdirk-3/4/5/437/548, wso-432/433/643/744/1254/1255',
    link: '/reference/schemes#diagonally-implicit-runge–kutta-schemes', why: 'stiff terms: each stage solved, by your solver or fixed-point stages' },
  { label: 'IMEX pairs', what: 'ars-111 .. ars-443; kc-ark-3, kc-ark-4, kc-ark-5, kc-ark-437, kc-ark-548 (embedded); pr-ssp2-222 .. pr-ssp3-433 (SSP explicit part); cb-2 .. cb-4, cn-rkw3 (low storage)',
    link: '/reference/schemes#imex-schemes', why: 'a stiff term beside a non-stiff one: the stiff one solved, the other explicit' },
  { label: 'Explicit multistep', what: 'ab-<k>', link: '/reference/schemes#linear-multistep-schemes',
    why: 'one residual per step from a history' },
  { label: 'Linear-SSP family', what: 'lssp-<s>, lssp-<s>-1', link: '/reference/schemes#the-linear-ssp-family',
    why: 'SSP of any stage count, the order on linear problems only' },
  { label: 'Second-order systems', what: 'rkn-4, rkn-64, rkn-1210; stormer-<k>, cowell-<k>',
    link: '/reference/schemes#the-nystrom-form', why: "y'' = f(t, y): another equation" },
  { label: 'Commutator-free Magnus', what: 'cf4-2, cf4-3opt, cf4-4, cf6-5, cf6-5b, cf6-5opt, cf8-11',
    link: '/reference/schemes#commutator-free-magnus-schemes', why: "y' = A(t) y by exponentials: another equation" },
]
const status = computed(() => `${result.value.fit.length} of ${picks.length} schemes fit` +
  (result.value.fit.length ? `: ${result.value.fit.map((p) => p.n).join(', ')}.` : '.'))
</script>

<template>
  <section class="selah-infographic selah-picker" :aria-labelledby="`${id}-t`">
    <div class="ig-head">
      <span class="ig-tag">{{ tag }}</span>
      <p :id="`${id}-t`" class="ig-title">Which scheme fits your problem</p>
      <p class="ig-sub">Set what your problem needs. The stability bounds are SELAH's own, computed from the tableaux;
        the register counts are the cheapest storage form of each scheme.</p>
    </div>

    <form class="picker" :aria-describedby="`${id}-h`" @submit.prevent>
      <p :id="`${id}-h`" class="sr">Set what your problem needs; the schemes that meet every need are listed first.</p>
      <fieldset>
        <legend>Strong stability</legend>
        <label class="tog"><input v-model="ssp" type="checkbox"><span>must be SSP <span class="hint">limiters, shocks,
          positivity</span></span></label>
        <label class="tog"><input v-model="down" type="checkbox"><span>I can write a downwind residual <span
          class="hint">F̃, the upwinding reversed: SSP of order 5</span></span></label>
      </fieldset>
      <fieldset>
        <legend>Order at least</legend>
        <div class="seg">
          <label v-for="o in orders" :key="o"><input v-model.number="ord" type="radio" :name="`${id}-ord`" :value="o">{{ o }}</label>
        </div>
      </fieldset>
      <fieldset>
        <legend>Registers at most <output :for="`${id}-reg`">{{ reg }}</output></legend>
        <input :id="`${id}-reg`" v-model.number="reg" type="range" min="1" :max="regMax" step="1"
               aria-label="register budget">
        <span class="hint">field-sized buffers you can afford</span>
      </fieldset>
      <fieldset>
        <legend>Waves: <span class="m">ω Δt</span> up to <output :for="`${id}-bi`">{{ fixed(bi, 1) }}</output></legend>
        <input :id="`${id}-bi`" v-model.number="bi" type="range" min="0" :max="biMax" step="0.1"
               aria-label="the imaginary-axis bound you need">
        <span class="hint">the imaginary-axis bound you need</span>
      </fieldset>
      <fieldset>
        <legend>Decay: <span class="m">λ Δt</span> up to <output :for="`${id}-br`">{{ fixed(br, 1) }}</output></legend>
        <input :id="`${id}-br`" v-model.number="br" type="range" min="0" :max="brMax" step="0.1"
               aria-label="the real-axis bound you need">
        <span class="hint">the real-axis bound you need</span>
      </fieldset>
      <fieldset>
        <legend>Splitting</legend>
        <label class="tog"><input v-model="spl" type="checkbox"><span>my operator splits in two exact sub‑flows</span></label>
      </fieldset>
    </form>

    <div class="res">
      <p class="sr" aria-live="polite">{{ status }}</p>
      <p class="rh"><span>{{ result.fit.length }}</span> schemes fit</p>
      <template v-for="fg in result.fitGroups" :key="fg.gr.key">
      <p class="gh"><a :href="withBase(fg.gr.link)">{{ fg.gr.label }}</a> <span>{{ fg.items.length }}</span></p>
      <ul class="cards">
        <li v-for="p in fg.items" :key="p.n" class="card">
          <div class="ch">
            <code class="nm">{{ p.n }}</code>
            <span v-if="cOf(p) > 0" class="pill ok">SSP C = {{ num(cOf(p)) }}<template v-if="p.dw > 0"> with F̃</template></span>
          </div>
          <div class="kvs">
            <span class="kv"><b>order</b> {{ p.o }}</span>
            <template v-if="p.split"><span class="kv"><b>bounds</b> set by your sub-flows</span></template>
            <template v-else>
              <span class="kv"><b>ωΔt</b> ≤ {{ fixed(p.bi ?? 0) }}</span>
              <span class="kv"><b>λΔt</b> ≤ {{ fixed(p.br ?? 0) }}</span>
              <span class="kv"><b>evals</b> {{ p.ev }}/step</span>
            </template>
            <span class="kv"><b>registers</b> {{ p.reg }} · {{ p.form }}</span>
            <span v-if="p.err !== null" class="kv" title="the 2-norm of the order p+1 error coefficients"><b>A<sup>(p+1)</sup></b> {{ p.err.toExponential(2) }}</span>
            <span v-if="p.amp !== null" class="kv" title="the largest amplification of a register's rounding over the stability region, in this form"><b>rounding ×</b> {{ num(p.amp, 1) }}</span>
          </div>
          <p v-if="p.note" class="nt">{{ p.note }}</p>
        </li>
      </ul>
      </template>
      <p v-if="!result.fit.length" class="empty">No scheme meets every need: relax the order, the register budget or a
        bound.</p>
      <details>
        <summary>The others, and why not</summary>
        <template v-for="ng in result.noGroups" :key="ng.gr.key">
        <p class="gh">{{ ng.gr.label }} <span>{{ ng.items.length }}</span></p>
        <ul class="cards dim">
          <li v-for="x in ng.items" :key="x.p.n" class="card">
            <div class="ch">
              <code class="nm">{{ x.p.n }}</code>
              <span v-if="cOf(x.p) > 0" class="pill ok">SSP C = {{ num(cOf(x.p)) }}<template v-if="x.p.dw > 0"> with F̃</template></span>
            </div>
            <p class="why">{{ x.reason }}</p>
          </li>
        </ul>
        </template>
      </details>
      <div class="beyond">
        <p class="gh">Not filtered here: they answer another question</p>
        <ul>
          <li v-for="o in others" :key="o.label"><a :href="withBase(o.link)">{{ o.label }}</a>: <code>{{ o.what }}</code>;
            {{ o.why }}</li>
        </ul>
        <p class="nt">Every family and its members: <a :href="withBase('/guide/schemes')">Schemes</a>.</p>
      </div>
    </div>
  </section>
</template>

<style scoped>
.picker { display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 10px 14px; margin: 0; }
.picker fieldset {
  display: flex;
  flex-direction: column;
  gap: 6px;
  min-width: 0;
  margin: 0;
  padding: 8px 12px 10px;
  border: 1px solid var(--line);
  border-radius: 8px;
  background: var(--ground);
}
.picker legend {
  padding: 0 4px;
  color: var(--muted);
  font-size: 12px;
  font-weight: 600;
  letter-spacing: 0.06em;
  line-height: 1.2;
  text-transform: uppercase;
}
.picker legend .m { font-size: 13px; letter-spacing: 0; text-transform: none; }
.picker output { color: var(--drop-text); font-family: var(--vp-font-family-mono); text-transform: none; }
.picker input[type=range] { width: 100%; accent-color: var(--drop); }
.hint { color: var(--muted); font-size: 12px; }
.tog { display: flex; align-items: baseline; gap: 8px; font-size: 14px; line-height: 1.45; cursor: pointer; }
.tog > span { flex: 1 1 0; min-width: 0; }
.tog .hint { display: block; }
.tog input { flex: none; margin: 0; accent-color: var(--drop); }
.seg { display: flex; gap: 4px; }
.seg label {
  position: relative;
  flex: 1;
  padding: 3px 0;
  border: 1px solid var(--line);
  border-radius: 6px;
  font-family: var(--vp-font-family-mono);
  font-size: 13px;
  font-weight: 500;
  text-align: center;
  cursor: pointer;
}
.seg input { position: absolute; opacity: 0; width: 1px; height: 1px; }
.seg label:has(input:checked) { border-color: var(--drop-text); background: var(--drop-text); color: var(--raised); }
.seg label:has(input:focus-visible) { outline: 2px solid var(--drop); outline-offset: 2px; }
.res { display: flex; flex-direction: column; gap: 10px; }
.selah-infographic .rh { margin-top: 4px; font-family: var(--selah-font-display); font-size: 20px; font-weight: var(--sumi-font-display-weight); line-height: 1.2; }
.rh span { color: var(--drop-text); }
.selah-infographic .cards {
  display: grid;
  grid-template-columns: repeat(auto-fill, minmax(240px, 1fr));
  gap: 10px;
  margin: 0;
  padding: 0;
  list-style: none;
}
.selah-infographic .card {
  display: flex;
  flex-direction: column;
  gap: 6px;
  min-width: 0;
  margin: 0;
  padding: 10px 12px;
  border: 1px solid var(--drop);
  border-radius: 9px;
  background: var(--ground);
}
.selah-infographic .dim .card { border-color: var(--line); }
.ch { display: flex; flex-wrap: wrap; align-items: center; gap: 8px; }
.nm { font-size: 15px; font-weight: 600; }
.fam { color: var(--muted); font-size: 12px; }
.kvs { display: flex; flex-wrap: wrap; gap: 4px 12px; font-size: 13px; font-variant-numeric: tabular-nums; }
.kv b { margin-right: 3px; color: var(--muted); font-weight: 500; }
.selah-infographic .nt { color: var(--muted); font-size: 12.5px; line-height: 1.45; }
.selah-infographic .why { color: var(--gap); font-size: 12.5px; line-height: 1.45; }
.empty { color: var(--muted); }
details summary { margin-bottom: 8px; color: var(--link); font-size: 14px; cursor: pointer; }
.selah-infographic .gh { margin: 6px 0 0; color: var(--muted); font-size: 12px; font-weight: 600; letter-spacing: 0.06em;
  text-transform: uppercase; }
.gh span { color: var(--drop-text); font-family: var(--vp-font-family-mono); }
.gh a { color: inherit; text-decoration: none; }
.gh a:hover { color: var(--link); }
.beyond { padding: 8px 12px; border: 1px dashed var(--line); border-radius: 8px; font-size: 13.5px; line-height: 1.5; }
.beyond ul { margin: 4px 0; padding-left: 18px; }
</style>
