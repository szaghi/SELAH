<script setup lang="ts">
// I6 · Choose a scheme (SELAH issue #7, step 3.2; the approved mockup of step 3.1), interactive: say what the problem
// needs (SSP, order, a register budget, the wave and decay time steps, a split operator) and the schemes that meet
// every need come first, sorted by residual evaluations per step, then registers; the others follow with the first
// reason they fail. The bounds, SSP coefficients, orders, evaluations and the cheapest storage form of each scheme are
// facts.json's (derived from the library's prints and A5, checked by scripts/check_docs.py --facts). The state is
// plain refs with a default, so the server-rendered page shows the default selection complete; nothing reads `window`.
// Colours from the theme tokens only (custom.css, .selah-infographic).
import { computed, ref, useId } from 'vue'
import { cheapest, facts, fixed, num, schemes, word } from './util'

withDefaults(defineProps<{ tag?: string }>(), { tag: 'Choose a scheme' })

const id = useId()
interface Pick {
  n: string; family: string; ev: number | null; o: number; C: number; bi: number | null; br: number | null
  reg: number; form: string; split: boolean; note: string
}
const picks: Pick[] = schemes.filter((s) => !s.additiveOnly).map((s) => {
  const best = cheapest(s)
  let note = ''
  if (s.family === 'leapfrog') {
    note = s.nu ? `RAW filter (ν = ${num(s.nu)}, α = ${num(s.alpha ?? 0)}): the computational mode damped by ` +
      `${num(1 - s.nu)} per step; amplitude order ${s.amplitudeOrder}` :
      `two-step: ${word(s.evaluations ?? 0)} evaluation per step after a start-up step; a constant dt`
  }
  return { n: s.name, family: facts.familyLabels[s.family], ev: s.family === 'splitting' ? null : (s.evaluations ?? null),
    o: s.order, C: s.ssp ?? 0, bi: s.family === 'splitting' ? null : (s.imag ?? 0),
    br: s.family === 'splitting' ? null : (s.real ?? 0), reg: best?.n ?? 0, form: best?.form.label ?? '',
    split: s.family === 'splitting', note }
})
const orders = [...new Set(picks.map((p) => p.o))].sort((a, b) => a - b)
const regMax = Math.max(...picks.map((p) => p.reg), ...schemes.flatMap((s) => Object.values(s.registers)))
const biMax = Math.ceil(Math.max(...picks.map((p) => p.bi ?? 0)))
const brMax = Math.ceil(Math.max(...picks.map((p) => p.br ?? 0)))

// the default selection, rendered on the server: order 2 or more, six registers, waves up to ωΔt = 1
const ssp = ref(false)
const ord = ref(2)
const reg = ref(6)
const bi = ref(1)
const br = ref(0)
const spl = ref(false)

function why(p: Pick): string {
  if (p.split && !spl.value) return 'needs an operator that splits in two exact sub-flows'
  if (p.o < ord.value) return `order ${p.o} < ${ord.value}`
  if (ssp.value && !(p.C > 0)) return 'not SSP'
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
  fit.sort((a, b) => (a.ev ?? 0) - (b.ev ?? 0) || a.reg - b.reg)
  return { fit, no }
})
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
      <ul class="cards">
        <li v-for="p in result.fit" :key="p.n" class="card">
          <div class="ch">
            <code class="nm">{{ p.n }}</code><span class="fam">{{ p.family }}</span>
            <span v-if="p.C > 0" class="pill ok">SSP C = {{ num(p.C) }}</span>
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
          </div>
          <p v-if="p.note" class="nt">{{ p.note }}</p>
        </li>
        <li v-if="!result.fit.length" class="empty">No scheme meets every need: relax the order, the register budget or a
          bound.</li>
      </ul>
      <details>
        <summary>The others, and why not</summary>
        <ul class="cards dim">
          <li v-for="x in result.no" :key="x.p.n" class="card">
            <div class="ch">
              <code class="nm">{{ x.p.n }}</code><span class="fam">{{ x.p.family }}</span>
              <span v-if="x.p.C > 0" class="pill ok">SSP C = {{ num(x.p.C) }}</span>
            </div>
            <p class="why">{{ x.reason }}</p>
          </li>
        </ul>
      </details>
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
.selah-infographic .rh { margin-top: 4px; font-family: var(--selah-font-display); font-size: 20px; font-weight: 800; line-height: 1.2; }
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
</style>
