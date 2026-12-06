<script setup lang="ts">
// I5 · Where it runs (SELAH issue #7, step 3.2; the approved mockup of step 3.1): each toolchain against each backend
// and precision, with the last recorded run. A build mode with no recorded run would show as such, never as a pass;
// a column a toolchain has no fobos mode for says so. The runs are facts.json's records (`runs`): scripts/check_docs.py
// --facts checks each mode against the fobos (its compiler, the column's flags, the programs it builds) and each
// number and date against the record it quotes (the Device page, the notes of the Installation page). A table, the
// mockup's matrix transposed (the backends down, the compilers across: three columns fit the docs' column, four did
// not); wider than a phone, it scrolls inside its frame. Colours from the theme tokens only (custom.css,
// .selah-infographic).
import { useId } from 'vue'
import { facts, precision, word, Word, type Run } from './util'

withDefaults(defineProps<{ tag?: string }>(), { tag: 'Where it runs' })

const id = useId()
const { columns, toolchains } = facts.runs
const backends = new Set(columns.map((c) => c.backend))
const precisions = new Set(toolchains.flatMap((t) => Object.values(t.cells).flat().map((r) => precision(r.mode))))
const title = `${Word(toolchains.length)} compilers, ${word(backends.size)} backends, ${word(precisions.size)} precisions`
const LABEL: Record<string, string> = { ok: 'ran, result recorded', partial: 'ran, some programs failed',
  old: `ran before ${facts.release}`, none: 'no mode' }
// the backends (facts.runs.columns) down, the toolchains across
const rows = columns.map((c) => ({
  ...c,
  cells: toolchains.map((t) => {
    const runs: Run[] = t.cells[c.key] ?? []
    const state = runs.length ? (runs.some((r) => r.state === 'ok') ? 'ok' : runs[0].state) : 'none'
    return { key: t.name, state, runs, many: runs.length > 1 }
  }),
}))
</script>

<template>
  <section class="selah-infographic selah-runs" :aria-labelledby="`${id}-t`">
    <div class="ig-head">
      <span class="ig-tag">{{ tag }}</span>
      <p :id="`${id}-t`" class="ig-title">{{ title }}</p>
      <p class="ig-sub">One kernel source serves the host and the GPU through FUNDAL's directives. A cell is green only
        for a run whose result is on record, with its date and where it ran.</p>
    </div>

    <div class="scroll">
      <table class="runs">
        <caption class="sr">Backends and precisions against compilers, with the last recorded run of the tests</caption>
        <thead>
          <tr>
            <th scope="col" class="lead">Backend</th>
            <th v-for="t in toolchains" :key="t.name" scope="col">
              <span class="comp">{{ t.name }}</span>
              <span class="ver">{{ t.version }}</span>
            </th>
          </tr>
        </thead>
        <tbody>
          <tr v-for="b in rows" :key="b.key">
            <th scope="row" class="lead">{{ b.label }}</th>
            <td v-for="c in b.cells" :key="c.key" class="c" :class="c.state">
              <span v-if="!c.runs.length" class="st">—<span class="sr"> {{ LABEL.none }}</span></span>
              <span v-for="(r, k) in c.runs" :key="k" class="run" :class="r.state">
                <span class="st">{{ r.passed }}/{{ r.of }}<span v-if="c.many || r.gpu" class="tag">
                  {{ r.gpu ? `${r.gpu} · ` : '' }}{{ precision(r.mode) }}</span></span>
                <span class="sr"> {{ LABEL[r.state] }}:</span>
                <span class="ev"><code>{{ r.mode }}</code></span>
                <span class="ev">{{ r.where }} · <span class="nw">{{ r.date }}</span></span>
                <span v-if="r.detail" class="ev">{{ r.detail.replace(/`/g, '') }}</span>
              </span>
            </td>
          </tr>
        </tbody>
      </table>
    </div>

    <div class="legend" aria-hidden="true">
      <span><i class="sw ok" />{{ LABEL.ok }}</span>
      <span><i class="sw warn" />{{ LABEL.partial }}</span>
      <span><i class="sw old" />{{ LABEL.old }}</span>
      <span><i class="sw na" />{{ LABEL.none }}: no fobos mode for it</span>
    </div>
  </section>
</template>

<style scoped>
.selah-infographic table.runs {
  display: table;
  width: 100%;
  min-width: 520px;
  margin: 0;
  border: 0;
  border-collapse: separate;
  border-spacing: 6px;
  table-layout: fixed;
  overflow-wrap: normal;
  font-variant-numeric: tabular-nums;
  line-height: 1.4;
}
.selah-infographic .runs tr,
.selah-infographic .runs tr:nth-child(2n) { background: transparent; border: 0; }
.selah-infographic .runs th,
.selah-infographic .runs td { border: 0; background: transparent; color: var(--ink); font-size: 14px; }
.selah-infographic .runs thead th { padding: 0 4px 2px; text-align: left; vertical-align: bottom; }
.selah-infographic .runs th.lead {
  width: 92px;
  padding: 8px 8px 8px 0;
  color: var(--drop-text);
  font-size: 12px;
  font-weight: 600;
  letter-spacing: 0.02em;
  text-align: left;
  vertical-align: top;
}
.selah-infographic .runs thead th.lead { vertical-align: bottom; }
.comp { display: block; font-family: var(--selah-font-display); font-size: 16px; font-weight: var(--sumi-font-display-weight); line-height: 1.2; }
.ver { display: block; color: var(--muted); font-family: var(--vp-font-family-mono); font-size: 12px; }
.selah-infographic .runs td.c {
  padding: 8px 10px;
  border: 1px solid var(--line);
  border-radius: 8px;
  vertical-align: top;
}
.selah-infographic .runs td.c.ok { border-color: var(--ok); background: var(--ok-soft); }
.selah-infographic .runs td.c.partial { border-color: var(--warn); background: var(--warn-soft); }
.selah-infographic .runs td.c.old { border-color: var(--warn); background: var(--warn-soft); }
.selah-infographic .runs td.c.none { border-color: transparent; }
.run { display: block; }
.run + .run { margin-top: 7px; padding-top: 6px; border-top: 1px solid var(--line); }
.st { display: block; font-family: var(--vp-font-family-mono); font-size: 15px; font-weight: 600; line-height: 1.25; }
.run.ok .st { color: var(--ok); }
.run.partial .st,
.run.old .st { color: var(--warn); }
.c.none .st { color: var(--muted); }
.st .tag { margin-left: 6px; color: var(--ink); font-family: var(--vp-font-family-base); font-size: 12px; font-weight: 500; }
.ev { display: block; margin-top: 2px; color: var(--muted); font-size: 12px; line-height: 1.4; }
.nw { white-space: nowrap; }
.selah-infographic .ev code { padding: 0; background: none; color: inherit; font-size: 11.5px; }
.legend .sw.old { border: 1px dashed var(--warn); background: var(--warn-soft); }
.legend .sw.na { background: none; }
</style>
