<script setup lang="ts">
// I3 · Ownership (SELAH issue #7, step 3.2; the approved mockup of step 3.1): who owns what in a SELAH-based solver,
// and the narrow seams between the three owners: the step calls between you and SELAH, device memory between SELAH
// and FUNDAL. The items (facts.json `ownership`: every code name in them is checked to be SELAH's, or a FUNDAL name
// SELAH's sources use) and the calls (facts.json `stepCalls`) are checked by scripts/check_docs.py --facts. Three
// columns side by side in a wide frame, two then one below 820 px of frame, stacked below 560 px. Colours from the
// theme tokens only (custom.css, .selah-infographic).
import { useId } from 'vue'
import { facts, segments } from './util'

withDefaults(defineProps<{ tag?: string }>(), { tag: 'Ownership' })

const id = useId()
const owners = [
  { key: 'caller', cls: 'you', tag: 'the caller', title: 'Your solver' },
  { key: 'selah', cls: 'selah', tag: 'the library', title: 'SELAH' },
  { key: 'fundal', cls: 'fundal', tag: 'the backend', title: 'FUNDAL' },
] as const
const columns = owners.map((o) => ({ ...o, items: facts.ownership[o.key].map((it) => ({
  what: segments(it.what), why: segments(it.why) })) }))
const names = facts.stepCalls.map((c) => c.name)
const seamCalls = [names.slice(0, 2).join(' · '), names.slice(2).join(' · ')]
</script>

<template>
  <section class="selah-infographic selah-ownership" :aria-labelledby="`${id}-t`">
    <div class="ig-head">
      <span class="ig-tag">{{ tag }}</span>
      <p :id="`${id}-t`" class="ig-title">You own the physics, SELAH owns the step</p>
      <p class="ig-sub">SELAH is a library you call, not a framework you live inside: it never sees your mesh, your
        boundary conditions or your physics, only the cells of the box you hand it.</p>
    </div>

    <div class="owners">
      <template v-for="(c, i) in columns" :key="c.key">
        <div class="own" :class="c.cls" role="group" :aria-labelledby="`${id}-${c.key}`">
          <span class="otag">{{ c.tag }}</span>
          <p :id="`${id}-${c.key}`" class="oname">{{ c.title }}</p>
          <ul>
            <li v-for="(it, j) in c.items" :key="j">
              <span class="what"><template v-for="(s, k) in it.what" :key="k"><code v-if="s.code">{{ s.t }}</code><template v-else>{{ s.t }}</template></template></span>
              <span class="why"><template v-for="(s, k) in it.why" :key="k"><code v-if="s.code">{{ s.t }}</code><template v-else>{{ s.t }}</template></template></span>
            </li>
          </ul>
        </div>
        <div v-if="i === 0" class="seam s1">
          <span><span class="sr">Between your solver and SELAH, the step calls: </span>{{ seamCalls[0] }}<br>{{ seamCalls[1] }}</span>
        </div>
        <div v-if="i === 1" class="seam s2">
          <span><span class="sr">Between SELAH and FUNDAL: </span>device memory<br>the kernels' directives</span>
        </div>
      </template>
    </div>

    <p class="rule"><strong>Two rules hold everything together.</strong> SELAH never writes a ghost cell, of a register
      or of <code>q</code>. You never write a register except <code>rhs_register()</code>, and only inside its stage
      window.</p>
  </section>
</template>

<style scoped>
.owners {
  display: grid;
  grid-template-columns: minmax(0, 1fr);
  grid-template-areas: "you" "s1" "selah" "s2" "fundal";
}
.own.you { grid-area: you; }
.own.selah { grid-area: selah; }
.own.fundal { grid-area: fundal; }
.seam.s1 { grid-area: s1; }
.seam.s2 { grid-area: s2; }
.own {
  display: flex;
  flex-direction: column;
  gap: 8px;
  min-width: 0;
  padding: 14px 16px 12px;
  border: 1px solid var(--line);
  border-radius: 10px;
  background: var(--ground);
}
.own.selah { border-color: var(--drop); background: var(--drop-soft); }
.otag {
  color: var(--muted);
  font-family: var(--vp-font-family-mono);
  font-size: 11px;
  font-weight: 500;
  letter-spacing: 0.12em;
  line-height: 1;
  text-transform: uppercase;
}
.own.selah .otag { color: var(--drop-text); }
.selah-infographic .oname {
  margin: 0;
  font-family: var(--selah-font-display);
  font-size: 22px;
  font-weight: var(--sumi-font-display-weight);
  line-height: 1.2;
}
.selah-infographic .own ul { display: flex; flex-direction: column; gap: 9px; margin: 0; padding: 0; list-style: none; }
.selah-infographic .own li { display: flex; flex-direction: column; gap: 1px; margin: 0; padding-left: 10px;
  border-left: 2px solid var(--line); line-height: 1.45; }
.selah-infographic .own.selah li { border-left-color: var(--drop); }
.what { font-weight: 600; }
.why { color: var(--muted); font-size: 13px; }
.seam { display: flex; align-items: center; justify-content: center; min-height: 54px; padding: 8px 6px; }
.seam > span {
  padding-left: 0;
  border-top: 1px dashed var(--drop);
  padding-top: 6px;
  color: var(--drop-text);
  font-family: var(--vp-font-family-mono);
  font-size: 11.5px;
  line-height: 1.5;
  text-align: center;
}
.rule { padding: 12px 14px; border: 1px solid var(--line); border-radius: 8px; background: var(--ground); }

/* caller and SELAH side by side, a vertical seam between; FUNDAL below */
@container (min-width: 560px) {
  .owners {
    grid-template-columns: minmax(0, 1fr) auto minmax(0, 1fr);
    grid-template-areas: "you s1 selah" "s2 s2 s2" "fundal fundal fundal";
  }
  .seam.s1 > span {
    writing-mode: vertical-rl;
    transform: rotate(180deg);
    border-top: 0;
    padding-top: 0;
    border-left: 1px dashed var(--drop);
    padding-left: 6px;
  }
}
/* the mockup's three columns */
@container (min-width: 820px) {
  .owners {
    grid-template-columns: minmax(0, 1fr) auto minmax(0, 1fr) auto minmax(0, 0.85fr);
    grid-template-areas: "you s1 selah s2 fundal";
  }
  .seam.s2 > span {
    writing-mode: vertical-rl;
    transform: rotate(180deg);
    border-top: 0;
    padding-top: 0;
    border-left: 1px dashed var(--drop);
    padding-left: 6px;
  }
}
</style>
