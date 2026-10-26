// Legend click for the Compare coverage plot: a clicked entry is dimmed to 50 % opacity instead of being
// hidden, and clicking it again restores it. Double-click dims every other entry of that legend group (or
// restores all, when that was already the case). Colour and shape entries combine: a set is dimmed if its
// colour entry OR its shape entry is dimmed.
// Uses Plotly's own API (window.Plotly.restyle, the plotly_legendclick events; returning false from the
// handler cancels Plotly's hide/show). Point traces carry {colour, shape} in `meta`, legend-entry traces
// {legend: group}. The connecting lines keep their opacity.
(function () {
  if (window.__coverageHighlightV3) return;
  window.__coverageHighlightV3 = true;

  function bind(gd) {
    if (gd.__hl3) return;
    const dim = { colour: new Set(), shape: new Set() };
    gd.__hl3 = dim;

    function wanted(t) {
      const m = t.meta || {};
      if (m.colour !== undefined) return dim.colour.has(m.colour) || dim.shape.has(m.shape) ? 0.5 : 1;
      if (m.legend) return dim[m.legend].has(t.name) ? 0.5 : 1;
      return null;
    }

    function apply() {
      const sig = gd.data.filter(t => t.meta && t.meta.legend).map(t => t.meta.legend + ':' + t.name).join('|');
      if (gd.__sig3 !== sig) {  // different legend entries (colour/shape choice changed): start fresh
        dim.colour.clear();
        dim.shape.clear();
        gd.__sig3 = sig;
      }
      const idx = [], ops = [];
      gd.data.forEach((t, i) => {
        const w = wanted(t);
        if (w !== null && (t.opacity === undefined ? 1 : t.opacity) !== w) { idx.push(i); ops.push(w); }
      });
      if (idx.length && window.Plotly) window.Plotly.restyle(gd, { opacity: ops }, idx);
    }

    const entryGroup = ev => { const t = gd.data[ev.curveNumber]; return t && t.meta && t.meta.legend ? t : null; };
    gd.on('plotly_legendclick', ev => {
      const t = entryGroup(ev);
      if (!t) return true;
      const set = dim[t.meta.legend];
      if (set.has(t.name)) set.delete(t.name); else set.add(t.name);
      apply();
      return false;
    });
    gd.on('plotly_legenddoubleclick', ev => {
      const t = entryGroup(ev);
      if (!t) return true;
      const g = t.meta.legend, set = dim[g];
      const others = gd.data.filter(x => x.meta && x.meta.legend === g && x.name !== t.name).map(x => x.name);
      const isolated = !set.has(t.name) && others.every(n => set.has(n));
      set.clear();
      if (!isolated) others.forEach(n => set.add(n));
      apply();
      return false;
    });
    gd.on('plotly_afterplot', apply);
    apply();
  }

  setInterval(() => document.querySelectorAll('.js-plotly-plot').forEach(gd => {
    if (gd.data && gd.on && gd.data.some(t => t.meta && t.meta.legend)) bind(gd);
  }), 400);
})();
