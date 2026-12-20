<script setup lang="ts">
// I4 · The verification ladder (SELAH issue #7, step 3.2; the approved mockup of step 3.1): how far each claim is
// backed, from "it builds" at the foot to "it runs on the GPU" at the top, with the verification cases where they sit
// (each chip links to its page; a case added in the latest release is marked). The pills state the evidence and,
// in the gap ink, where it stops (the mockup's recommendation: the gaps are shown). Cases, counts, the golden file,
// the mutants and the runs are facts.json's, checked by scripts/check_docs.py --facts. Colours from the theme tokens
// only (custom.css, .selah-infographic).
import { useId } from 'vue'
import { withBase } from 'vitepress'
import { facts, listing, precision } from './util'

withDefaults(defineProps<{ tag?: string }>(), { tag: 'The verification ladder' })

const id = useId()
const { programs, golden, mutants, release, cases, followUp } = facts
const toolchains = facts.runs.toolchains
const byGroup = (g: string) => cases.filter((c) => c.group === g)

// the device rung: every run of a GPU cell
const gpuRuns = toolchains.flatMap((t) => t.cells.gpu ?? [])
const gpus = [...new Set(gpuRuns.map((r) => r.gpu ?? ''))].filter(Boolean)
const devicePills = gpuRuns.map((r) => ({
  cls: r.state === 'ok' ? 'ok' : 'warn',
  text: `${r.gpu} · ${precision(r.mode)} ${r.passed}/${r.of}` +
    (r.state === 'ok' ? ` · ${r.where.replace(/^medooza /, '')}` : ` · ${r.date}, before ${release}`),
}))
const deviceModes = [...new Set(gpuRuns.map((r) => r.mode))]

// the foot: the host runs of every toolchain
const hostPills = toolchains.map((t) => {
  const r8 = t.cells.r8?.[0]
  const r4 = t.cells.r4?.[0]
  return { cls: r8?.state === 'ok' && r4?.state === 'ok' ? 'ok' : 'warn',
    text: `${t.name} ${r8 ? `${r8.passed}/${r8.of}` : '—'} · R4P ${r4 ? `${r4.passed}/${r4.of}` : '—'}` }
})
const missing = facts.goldenMissing.map((m) => m.replace(/`/g, '').replace(/^the /, ''))
const onNew = mutants.count - mutants.onPreviousRelease

const rungs = [
  { key: 'device', title: 'Runs on the GPU',
    text: `${listing(deviceModes)} on ${listing(gpus.map((g) => `an ${g}`))}: every program a device build has, ` +
      `${deviceModes.map((m) => facts.modes[m]).join(' and ')} of them.`,
    pills: devicePills },
  { key: 'guard', title: 'Guarded against change',
    text: `A golden file pins ${golden.values} values; ${mutants.count} mutants must each turn a test red.`,
    pills: [
      { cls: 'ok', text: `golden v${golden.version}: ${golden.cases} cases, ${golden.values} values` },
      ...(missing.length ? [{ cls: 'gap', text: `golden v${golden.version}: no ${listing(missing)} values` }] : []),
      { cls: 'ok', text: `${mutants.killed} of ${mutants.count} mutants killed · ${mutants.date}` },
      // the release's code without a mutant is a gap; with some, how many (which features they cover: C6's table)
      onNew ? { cls: 'ok', text: `${onNew} of ${mutants.count} mutants on ${release}'s additions` }
        : { cls: 'gap', text: `no mutant on ${release} code` },
    ] },
  { key: 'amos', title: 'Verified against AMOS oracles', group: 'AMOS Oracles',
    text: 'External-oracle 3-D oblique Maxwell–Whistler, 9-component GLM-MHD stage-time forcing, 4-grid Roache GCI, and relativistic particle pushers.' },
  { key: 'contracts', title: 'Keeps its contracts', group: 'Contracts',
    text: 'What a caller relies on: the stage contract, ADAM bitwise, storage forms to round-off, precision.' },
  { key: 'properties', title: 'Has its properties', group: 'Properties',
    text: 'Strong stability, conservation through stage_weight, bounded energy, exact decay, the filter\'s damping.' },
  { key: 'accuracy', title: 'Reaches its order', group: 'Accuracy',
    text: 'Observed orders on scalar ODEs, through the stepper, for every splitting, particle flow and the leapfrog.' },
  { key: 'tests', title: 'Builds and passes',
    text: `${programs.total} test programs (${programs.regular} tests, ${programs.xfail} expected failures), ` +
      `${listing(toolchains.map((t) => t.name))}, R8P and R4P.`,
    pills: hostPills },
].map((r, i, all) => ({ ...r, level: all.length - i, chips: r.group ? byGroup(r.group) : [] }))
// the legend names the follow-up only while a gap is shown
const gaps = rungs.some((r) => r.pills?.some((p) => p.cls === 'gap'))
</script>

<template>
  <section class="selah-infographic selah-ladder" :aria-labelledby="`${id}-t`">
    <div class="ig-head">
      <span class="ig-tag">{{ tag }}</span>
      <p :id="`${id}-t`" class="ig-title">What backs each claim</p>
      <p class="ig-sub">Every statement in these docs points to a program that checks it. The ladder groups the
        {{ cases.length }} cases by what they prove, and says where the evidence stops.</p>
    </div>

    <ol class="ladder" reversed :aria-label="`The verification ladder, from its top (${rungs.length}) to its foot (1)`">
      <li v-for="r in rungs" :key="r.key" class="rung" :class="r.key">
        <span class="lvl" aria-hidden="true">{{ r.level }}</span>
        <p class="rname">{{ r.title }}</p>
        <p class="rtext">{{ r.text }}</p>
        <p v-if="r.pills" class="pills">
          <span v-for="(p, k) in r.pills" :key="k" class="pill" :class="p.cls">
            <span class="sr">{{ p.cls === 'ok' ? 'recorded: ' : p.cls === 'gap' ? 'not covered yet: ' : 'before the release: ' }}</span>{{ p.text }}</span>
        </p>
        <ul v-if="r.chips.length" class="chips">
          <li v-for="c in r.chips" :key="c.id" class="chip" :class="{ new: c.new }">
            <a :href="withBase(c.link)"><b>{{ c.id }}</b> {{ c.title }}<span v-if="c.new" class="sr"> (added in
              {{ release }})</span></a>
          </li>
        </ul>
      </li>
    </ol>

    <div class="legend" aria-hidden="true">
      <span><i class="sw drop" />a case added in {{ release }}</span>
      <span><span class="pill ok">ok</span> a recorded result</span>
      <span><span class="pill warn">before</span> recorded before {{ release }}</span>
      <span v-if="gaps"><span class="pill gap">gap</span> not covered yet (issue #{{ followUp.issue }}, {{ followUp.decision }})</span>
    </div>
  </section>
</template>

<style scoped>
.selah-infographic .ladder {
  position: relative;
  display: flex;
  flex-direction: column;
  gap: 10px;
  margin: 0;
  padding: 0;
  list-style: none;
}
.ladder::before {
  content: "";
  position: absolute;
  left: 15px;
  top: 10px;
  bottom: 10px;
  width: 2px;
  background: var(--line);
}
.selah-infographic .rung {
  position: relative;
  display: flex;
  flex-direction: column;
  gap: 6px;
  min-width: 0;
  margin: 0;
  padding: 12px 14px 12px 48px;
  border: 1px solid var(--line);
  border-radius: 10px;
  background: var(--ground);
}
.lvl {
  position: absolute;
  left: 4px;
  top: 12px;
  display: grid;
  place-items: center;
  width: 24px;
  height: 24px;
  box-sizing: border-box;
  border: 2px solid var(--drop);
  border-radius: 50%;
  background: var(--raised);
  color: var(--drop-text);
  font-family: var(--vp-font-family-mono);
  font-size: 12px;
  font-weight: 600;
}
.selah-infographic .rname { font-family: var(--selah-font-display); font-size: 18px; font-weight: var(--sumi-font-display-weight); line-height: 1.25; }
.selah-infographic .rtext { color: var(--muted); font-size: 14px; line-height: 1.5; }
.selah-infographic .pills { display: flex; flex-wrap: wrap; gap: 6px; }
.pills .pill { white-space: normal; }
.selah-infographic .chips { display: flex; flex-wrap: wrap; gap: 6px; margin: 2px 0 0; padding: 0; list-style: none; }
.selah-infographic .chip { margin: 0; border: 1px solid var(--line); border-radius: 6px; background: var(--raised);
  font-size: 12.5px; line-height: 1.5; }
.selah-infographic .chip a { display: block; padding: 2px 9px; color: var(--ink); font-weight: 400; text-decoration: none; }
.selah-infographic .chip a:hover { text-decoration: underline; }
.chip b { margin-right: 3px; color: var(--drop-text); font-family: var(--vp-font-family-mono); font-weight: 600; }
.selah-infographic .chip.new { border-color: var(--drop); border-width: 1.5px; background: var(--drop-soft); }
</style>
