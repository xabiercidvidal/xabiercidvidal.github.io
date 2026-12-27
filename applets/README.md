# BSM signature applets: how to add one

`index.html` loads `core.js` (shared engine), `applets.css` (shared look) and one file per applet.
To add an applet: write `my-applet.js`, add a `<script>` line in `index.html`. Nothing else.

```js
Applets.register({
  id: 'my-applet',                       // used in the address: /applets/#my-applet?mass=5
  tab: {en, gl}, tag: {en, gl},          // short name (2-4 words) and one short line under it (e.g. "LHCb · dimuon resonance")
  title: {en, gl}, blurb: {en, gl},      // heading and 1-2 sentences for a curious non-expert
  work: {en, gl},                        // optional: one line on Xabi's papers on the topic
  presets: [{label:{en,gl}, set:{mass:5}}],       // 3-4 instructive starting points
  params: [
    {id:'mass', label:{en,gl}, unit:'GeV', min, max, value, log:true, step, digits:3, fmt:(v,state)=>'…', hint:{en,gl}, when:state=>true},
    {id:'mode', type:'choice', label, value:'a', options:[{value:'a',label:{en,gl}}]},
    {id:'veto', type:'check', label, value:false},
  ],
  constrain(state){ /* optional: edit state in place to keep it physical */ },
  compute(state, {seed, rng}){ return model },    // pure; rng(k) gives an independent reproducible stream
  readouts(state, model){ return [{label, value:'3.2 ps', note, hot:true}] },   // 4-6 key numbers
  panels: [                                        // panels[0] is the lead picture; the rest go below
    {title:{en,gl}, caption:{en,gl}, span:'half'|'full', key:[{color,label,type:'line|dash|dot|'}], when, draw(host, state, model){ … }},
  ],
  physics: {en:'<p>…</p><p class="eq">…</p>', gl:'…'},   // HTML; short; formulas with <sub>/<sup>
  caveat: {en, gl},                                       // what is simplified / not official
  refs: [{text:{en,gl}, url}],
});
```

Labels everywhere (not the `physics` HTML) accept `m_{A′}` and `10^{-8}`.
Helpers (`const A = Applets`): `A.t({en,gl})`, `A.sig(v,n)`, `A.num(v,decimals)`, `A.si(v,'s')`, `A.rng/gauss/expo/poisson/normPdf/erf`,
`A.lin/geo/interp/clamp`, `A.v4.{add,mass,p,pt,eta,phi,boost,decay}`, `A.set({id:value})` (from a plot click), `A.C` colours.

`A.plot(host,{x:{min,max,log,label,ticks},y:{…},height,label})` returns chainable
`area, line, region, hist, points, vline, hline, vband, text, marker, stamp, onPick, hover`, plus `x()`, `y()` scales.
`A.scene(host,{w,h,label})` is a free drawing (event display) on navy: `line, path, dot, rect, text, add`.

`A.view3d(host, {key, Z, R, center, focus, zoom, zoomMax, tMax, dur, yaw, pitch, pace, label, draw(g,t), onTime})` is the interactive event display:
animated 3D picture with play, time slider, rotation, zoom towards `focus` and preset views, all provided. Units cm and ns, beam along z.
- `Z`, `R`: half length and half height (cm) that fill the picture at zoom 1; `center`: what is in the middle; `focus`: where the zoom goes (e.g. the decay vertex).
- `key`: string identifying the event; when it changes the animation restarts. Build it from the event only, so language changes do not restart it.
- `draw(g,t)`: draw everything for time t (ns). `g.line, dot, poly, ring, tube, rect(z,hx,hy), track(pts,t,color,{t0,v}), label(p,{en,gl})`; `g.N` = colours on navy; `g.small` on phones; `g.zoom`.
- `g.track` draws only the part of a path already travelled and returns `{started, done, at}`.
- `A.detector.lhcb(g,{muon})`, `A.detector.lhcbPath(p,q,from,zEnd)` (track with the magnet kick), `A.detector.barrel(g)` (generic cylinder).

Rules for a consistent look
- Colour meaning is fixed: `C.signal` new physics signal, `C.bkg` Standard Model background and muons, `C.photon` photons,
  `C.sector` dark/hidden states (`C.sectorNavy`, `C.signalNavy` on navy drawings), `C.excl` already-excluded regions, `C.ink` data points. Text is never coloured with data colours.
- Every plot with random numbers calls `.stamp({en:'Simulated',gl:'Simulado'})`.
- Every plot has a `.hover`; parameter planes have `.onPick` to move the point, and a `.marker` at the current point.
- Only numbers that can be traced to a paper listed in `refs`, or computed from formulas stated in `physics`.
- Plain language; sentence case; "LHCb" and "CODEX-b" keep their capitals. No em dashes.
