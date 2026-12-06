<script setup lang="ts">
// I2 · The catalogue (SELAH issue #7, step 3.2; the approved mockup of step 3.1): every scheme against every storage
// form, a ring sized by the registers the form allocates (registers_needed, the residual buffer included), the fewest
// for the scheme filled; the diagonally implicit schemes and the IMEX pairs (#13) in the Butcher form, a pair of depth
// 2 or 3 also in the low-storage IMEX form. The schemes, stages, orders, SSP coefficients, forms and register counts are facts.json's
// (derived from the library's own prints and checked by scripts/check_docs.py --facts). A table: wider than a phone,
// it scrolls inside its frame. Colours from the theme tokens only (custom.css, .selah-infographic).
import { useId } from 'vue'
import { cheapest, facts, forms, num, schemes, word, Word, type Scheme } from './util'

withDefaults(defineProps<{ tag?: string }>(), { tag: 'The catalogue' })

const id = useId()
const families = Object.keys(facts.familyLabels)
const groups = families.map((f) => ({
  family: f,
  label: facts.familyLabels[f],
  rows: schemes.filter((s) => s.family === f).map((s) => ({ s, best: cheapest(s)?.n })),
})).filter((g) => g.rows.length)

// the stages (a splitting's flows, the leapfrog's evaluations per step) and the order, each with a note under it
function stages(s: Scheme): [string, string] {
  if (s.family === 'splitting') return [String(s.flows), 'flows']
  if (s.family === 'leapfrog') return [String(s.evaluations), 'two-step']
  if (s.family === 'multistep') return [String(s.evaluations), `${s.steps}-step`]
  return [String(s.stages), '']
}
function order(s: Scheme): [string, string] {
  return s.amplitudeOrder && s.amplitudeOrder !== 'exact' ? [String(s.order), `amplitude ${s.amplitudeOrder}`]
    : [String(s.order), '']
}
// a ring's radius (px) from the register count
const radius = (n: number) => 4 + 1.5 * n

// the subtitle's example: the scheme whose cheapest form saves the most registers on its dearest
const saving = schemes.map((s) => {
  const counts = forms.filter((f) => s.registers[f.value] !== undefined).map((f) => ({ f, n: s.registers[f.value] }))
  const most = counts.reduce((a, b) => (b.n > a.n ? b : a), counts[0] ?? { f: forms[0], n: 0 })
  const least = counts.reduce((a, b) => (b.n < a.n ? b : a), counts[0] ?? { f: forms[0], n: 0 })
  return { s, most, least, gain: most.n - least.n }
}).reduce((a, b) => (b.gain > a.gain ? b : a))
const title = `${Word(schemes.length)} schemes, ${word(forms.length)} storage forms`
</script>

<template>
  <section class="selah-infographic selah-catalogue" :aria-labelledby="`${id}-t`">
    <div class="ig-head">
      <span class="ig-tag">{{ tag }}</span>
      <p :id="`${id}-t`" class="ig-title">{{ title }}</p>
      <p class="ig-sub">One scheme can run in several storage forms: the same stages and the same solution to round-off,
        with fewer registers. <code>{{ saving.s.name }}</code> needs {{ word(saving.most.n) }} field-sized buffers in
        {{ saving.most.f.label }} form and {{ word(saving.least.n) }} in {{ saving.least.f.label }}.</p>
    </div>

    <div class="scroll">
      <table class="cat">
        <caption class="sr">SELAH's schemes against its storage forms: the registers each form needs (none where the
          scheme has no such form)</caption>
        <thead>
          <tr>
            <th scope="col" class="lead">Scheme</th>
            <th scope="col">Stages</th>
            <th scope="col">Order</th>
            <th scope="col">SSP <i>C</i></th>
            <th v-for="f in forms" :key="f.value" scope="col" class="f"><span>{{ f.label }}</span></th>
          </tr>
        </thead>
        <tbody v-for="g in groups" :key="g.family">
          <tr class="fam">
            <th :colspan="4 + forms.length" scope="rowgroup">{{ g.label }}</th>
          </tr>
          <tr v-for="r in g.rows" :key="r.s.name">
            <th scope="row" class="lead"><code>{{ r.s.name }}</code></th>
            <td>{{ stages(r.s)[0] }}<span v-if="stages(r.s)[1]" class="sub">{{ stages(r.s)[1] }}</span></td>
            <td>{{ order(r.s)[0] }}<span v-if="order(r.s)[1]" class="sub">{{ order(r.s)[1] }}</span></td>
            <td>
              <span v-if="r.s.ssp" class="pill ok">{{ num(r.s.ssp) }}</span>
              <span v-else class="none"><span aria-hidden="true">—</span><span class="sr">{{ r.s.family === 'dirk' ||
                r.s.family === 'imex' ? 'no SSP coefficient in the tableau' : 'not SSP' }}</span></span>
            </td>
            <td v-if="r.s.additiveOnly" :colspan="forms.length" class="note">composes the field step with a flow of
              yours: <code>additive_splitting</code> only, no storage form</td>
            <template v-else>
              <td v-for="f in forms" :key="f.value" :class="{ best: r.s.registers[f.value] === r.best }">
                <template v-if="r.s.registers[f.value] !== undefined">
                  <span class="bub" :style="{ '--r': `${radius(r.s.registers[f.value])}px` }" aria-hidden="true" />
                  <span class="n">{{ r.s.registers[f.value] }}</span>
                  <span v-if="r.s.registers[f.value] === r.best" class="sr"> (the fewest)</span>
                </template>
                <span v-else class="none"><span aria-hidden="true">·</span><span class="sr">no such form</span></span>
              </td>
            </template>
          </tr>
        </tbody>
      </table>
    </div>

    <div class="legend">
      <span><i class="bub inline" aria-hidden="true" />registers the form allocates, the residual buffer included
        (<code>registers_needed</code>)</span>
      <span><i class="bub inline best" aria-hidden="true" />the fewest for that scheme</span>
      <span><b class="none" aria-hidden="true">·</b>&nbsp;no such form</span>
    </div>
  </section>
</template>

<style scoped>
.selah-infographic table.cat {
  display: table;
  width: 100%;
  min-width: 560px;
  margin: 0;
  border: 0;
  border-collapse: separate;
  border-spacing: 0;
  font-size: 13px;
  line-height: 1.35;
  overflow-wrap: normal;
  font-variant-numeric: tabular-nums;
}
.selah-infographic .cat tr,
.selah-infographic .cat tr:nth-child(2n) { background: transparent; border: 0; }
.selah-infographic .cat th,
.selah-infographic .cat td {
  position: relative;
  height: 46px;
  padding: 3px 2px;
  border: 0;
  border-bottom: 1px solid var(--line);
  background: transparent;
  color: var(--ink);
  font-size: 13px;
  text-align: center;
  vertical-align: middle;
}
.selah-infographic .cat td .sub { display: block; color: var(--muted); font-size: 10.5px; line-height: 1.2; white-space: nowrap; }
.selah-infographic .cat thead th {
  height: auto;
  padding-bottom: 8px;
  color: var(--muted);
  font-size: 11.5px;
  font-weight: 600;
  letter-spacing: 0.01em;
  vertical-align: bottom;
}
.selah-infographic .cat thead th.f { width: 46px; color: var(--drop-text); text-align: center; }
/* the form names upright where the frame is wide, turned a quarter where six columns must fit a docs column */
.selah-infographic .cat thead th.f > span { display: inline-block; }
@container (max-width: 720px) {
  .selah-infographic .cat thead th.f > span {
    writing-mode: vertical-rl;
    transform: rotate(180deg);
    white-space: nowrap;
    text-align: left;
  }
}
.selah-infographic .cat th.lead { text-align: left; padding-left: 0; white-space: nowrap; }
.selah-infographic .cat tbody th.lead { font-weight: 500; }
.selah-infographic .cat tbody th.lead code { font-size: 12px; }
.selah-infographic .cat tr.fam th {
  height: auto;
  padding: 16px 0 6px;
  border-bottom: 1px solid var(--mesh);
  color: var(--ink);
  font-family: var(--selah-font-display);
  font-size: 15px;
  font-weight: var(--sumi-font-display-weight);
  text-align: left;
}
.selah-infographic .cat .none { color: var(--mesh); }
.selah-infographic .cat td .n { position: relative; font-family: var(--vp-font-family-mono); font-size: 13px; font-weight: 500; }
.selah-infographic .cat td.note { color: var(--muted); font-size: 13px; text-align: left; }
.bub {
  position: absolute;
  left: 50%;
  top: 50%;
  width: calc(2 * var(--r));
  height: calc(2 * var(--r));
  box-sizing: border-box;
  transform: translate(-50%, -50%);
  border: 1.5px solid var(--drop);
  border-radius: 50%;
  background: var(--drop-soft);
}
td.best .bub,
.bub.best { border-width: 2.5px; background: var(--drop-mid); }
.bub.inline {
  position: relative;
  left: 0;
  top: 0;
  display: inline-block;
  width: 18px;
  height: 18px;
  transform: none;
  vertical-align: middle;
}
.legend .none { color: var(--mesh); font-weight: 700; }
</style>
