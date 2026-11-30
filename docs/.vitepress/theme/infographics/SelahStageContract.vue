<script setup lang="ts">
// I1 · The stage contract (SELAH issue #7, step 3.2; the approved mockup of step 3.1): the calls of one step in order,
// who acts at each (the caller's lane above, SELAH's below) and the stage window, where the two register pointers are
// live. The calls and their required arguments, the count and the forms that keep the stage state in q come from
// facts.json (checked by scripts/check_docs.py --facts). A drawing of fixed geometry (viewBox 680 x 424) that scrolls
// inside its frame below 600 px; an ordered list carries the same sequence for a screen reader. Colours from the
// theme tokens only (custom.css, .selah-infographic).
import { useId } from 'vue'
import { facts, forms, signature, word } from './util'

withDefaults(defineProps<{ tag?: string }>(), { tag: 'The stage contract' })

const id = useId()
const calls = facts.stepCalls
const [beginStep, beginStage, endStage, finishStep] = calls
// the drawing's call boxes: the name, then its arguments
const boxes = calls.map((c, i) => ({ name: c.name, args: `(${c.args.join(', ')})`, x: [10, 184, 350, 520][i],
  w: [150, 146, 146, 150][i], window: i === 1 || i === 2 }))
const butcher = forms.find((f) => !f.stateIsQ)
const inPlace = forms.filter((f) => f.stateIsQ).map((f) => f.short)
const inPlaceLines = [inPlace.slice(0, 3).join(', ') + (inPlace.length > 3 ? ',' : ''), inPlace.slice(3).join(', ')]
const title = `One step, ${word(calls.length)} calls, two owners`
const desc = `One step of any scheme: ${signature(beginStep)}; then for k from 1 to stages(): ${signature(beginStage)}, ` +
  `the caller fills the ghost cells of the stage state and writes its residual into rhs_register(), ` +
  `${signature(endStage)}; then ${signature(finishStep)}. Inside the stage window of k, stage_state() and ` +
  `rhs_register() are live; outside it they are null.`
</script>

<template>
  <section class="selah-infographic selah-stage-contract" :aria-labelledby="`${id}-t`">
    <div class="ig-head">
      <span class="ig-tag">{{ tag }}</span>
      <p :id="`${id}-t`" class="ig-title">{{ title }}</p>
      <p class="ig-sub">Whatever the scheme or the storage form, a step is the same sequence. You own the solution, its
        ghosts and the residual; SELAH owns the registers and every update rule.</p>
    </div>

    <div class="scroll">
      <svg viewBox="0 0 680 424" role="img" :aria-labelledby="`${id}-st ${id}-sd`" focusable="false">
        <title :id="`${id}-st`">The stage contract: the calls of one step and who acts at each</title>
        <desc :id="`${id}-sd`">{{ desc }}</desc>
        <defs>
          <marker :id="`${id}-ar`" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">
            <path d="M0,0 L10,5 L0,10 z" style="fill: var(--mesh)" />
          </marker>
          <marker :id="`${id}-ard`" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">
            <path d="M0,0 L10,5 L0,10 z" style="fill: var(--drop)" />
          </marker>
        </defs>

        <!-- the two lanes and the stage window -->
        <rect x="0" y="16" width="680" height="132" rx="8" style="fill: var(--ground); stroke: var(--line)" />
        <rect x="0" y="262" width="680" height="132" rx="8" style="fill: var(--drop-soft); stroke: var(--line)" />
        <rect x="174" y="4" width="332" height="400" rx="12" style="fill: none; stroke: var(--drop); stroke-dasharray: 5 5" />
        <text x="12" y="36" class="mono muted" font-size="11" letter-spacing="1.2">YOUR SOLVER</text>
        <text x="12" y="282" class="mono drop" font-size="11" letter-spacing="1.2">SELAH STEPPER</text>

        <!-- the caller's lane -->
        <g font-size="12.5">
          <text x="12" y="66">time loop, <tspan class="mono">q</tspan>,</text>
          <text x="12" y="84">ghosts, residual</text>
          <text x="522" y="66">reflux with</text>
          <text x="522" y="84" class="mono" font-size="12">stage_weight(k)</text>
        </g>
        <g font-size="12">
          <rect x="186" y="26" width="308" height="26" rx="5" style="fill: var(--raised); stroke: var(--line)" />
          <text x="196" y="43"><tspan class="drop mono">1</tspan>  evaluate on <tspan class="mono">q</tspan> or <tspan class="mono">stage_state()</tspan></text>
          <rect x="186" y="58" width="308" height="26" rx="5" style="fill: var(--raised); stroke: var(--line)" />
          <text x="196" y="75"><tspan class="drop mono">2</tspan>  fill the ghosts of the stage state</text>
          <rect x="186" y="90" width="308" height="26" rx="5" style="fill: var(--raised); stroke: var(--line)" />
          <text x="196" y="107"><tspan class="drop mono">3</tspan>  write the residual into <tspan class="mono">rhs_register()</tspan></text>
        </g>

        <!-- the calls -->
        <g v-for="b in boxes" :key="b.name">
          <rect :x="b.x" y="170" :width="b.w" height="48" rx="6"
                :style="{ fill: 'var(--raised)', stroke: b.window ? 'var(--drop)' : 'var(--mesh)' }" />
          <text :x="b.x + b.w / 2" y="190" text-anchor="middle" class="mono" font-size="13">{{ b.name }}</text>
          <text :x="b.x + b.w / 2" y="208" text-anchor="middle" class="mono muted" font-size="11.5">{{ b.args }}</text>
        </g>
        <g style="stroke: var(--mesh); stroke-width: 1.4; fill: none">
          <path d="M160 194 H180" :marker-end="`url(#${id}-ar)`" />
          <path d="M330 194 H346" :marker-end="`url(#${id}-ar)`" />
          <path d="M496 194 H516" :marker-end="`url(#${id}-ar)`" />
        </g>
        <path d="M423 218 V236 H257 V222" style="fill: none; stroke: var(--drop); stroke-width: 1.6"
              :marker-end="`url(#${id}-ard)`" />
        <text x="340" y="252" text-anchor="middle" class="mono drop" font-size="11.5">next k, up to stages()</text>

        <!-- SELAH's lane -->
        <g font-size="12">
          <text x="12" y="306">copies <tspan class="mono">q</tspan>ⁿ where the</text>
          <text x="12" y="324">form needs it</text>
          <text x="186" y="306">builds the stage state</text>
          <text x="186" y="324" class="muted">{{ butcher?.label }} form; the others</text>
          <text x="186" y="342" class="muted">keep it in <tspan class="mono">q</tspan></text>
          <text x="352" y="306">advances <tspan class="mono">q</tspan> in place</text>
          <text x="352" y="324" class="muted">{{ inPlaceLines[0] }}</text>
          <text x="352" y="342" class="muted">{{ inPlaceLines[1] }}</text>
          <text x="522" y="306">the {{ butcher?.label }} update</text>
          <text x="522" y="324" class="muted">(and <tspan class="mono">dq</tspan>); the leapfrog</text>
          <text x="522" y="342" class="muted">keeps its history</text>
        </g>
        <text x="340" y="419" text-anchor="middle" class="mono drop" font-size="11">the stage window of k:
          stage_state(), rhs_register() live · outside it: null</text>
      </svg>
    </div>

    <ol class="sr">
      <li>{{ signature(beginStep) }}: SELAH copies qⁿ where the form needs it.</li>
      <li>For k from 1 to stages(): {{ signature(beginStage) }}, where SELAH builds the stage state ({{ butcher?.label }}
        form; the others keep it in q).</li>
      <li>Inside the stage window, you evaluate on q or stage_state(), fill the ghost cells of the stage state, and
        write the residual into rhs_register().</li>
      <li>{{ signature(endStage) }}: SELAH advances q in place in the {{ inPlace.join(', ') }} forms; then the next k.</li>
      <li>{{ signature(finishStep) }}: the {{ butcher?.label }} update (and dq); the leapfrog keeps its history. You
        reflux with stage_weight(k).</li>
      <li>Outside the stage window, stage_state() and rhs_register() are null.</li>
    </ol>

    <div class="legend" aria-hidden="true">
      <span><i class="sw ground" />the caller's side</span>
      <span><i class="sw drop" />SELAH's side</span>
      <span><i class="sw window" />the stage window</span>
    </div>
  </section>
</template>

<style scoped>
.scroll > svg { width: 100%; min-width: 540px; }
</style>
