/* CaeNDR QTG map. No dependencies.
 *   <div data-qtg-map data-src="qtg.json"></div>
 * or QtgMap.render(element, data)
 */
(function () {
  'use strict';
  var NS = 'http://www.w3.org/2000/svg';
  var METHODS = [['association', 'Association mapping'], ['linkage', 'Linkage mapping'], ['BSA', 'Bulk segregant analysis'], ['candidate', 'Candidate gene']];
  var LABEL = {}; METHODS.forEach(function (m) { LABEL[m[0]] = m[1]; });
  var H = 470, TOP = 14, GAP = 16, FOOT = 34, NARROWEST = 700;

  // Sheet text only ever enters the page as text nodes or attributes, never as HTML.
  function put(node, attrs, kids) {
    Object.keys(attrs || {}).forEach(function (k) { if (attrs[k] != null) node.setAttribute(k, attrs[k]); });
    [].concat(kids == null ? [] : kids).forEach(function (c) { node.appendChild(typeof c === 'object' ? c : document.createTextNode(c)); });
    return node;
  }
  function el(tag, attrs, kids) { return put(document.createElement(tag), attrs, kids); }
  function svg(tag, attrs, kids) { return put(document.createElementNS(NS, tag), attrs, kids); }
  function uniq(a) { return a.filter(function (v, i) { return v && a.indexOf(v) === i; }); }
  function doi(p) { return 'https://doi.org/' + encodeURI(p.doi).replace(/[?#]/g, encodeURIComponent); }
  // Italicize species and gene names inside free text.
  function rich(text) {
    return text.split(/(Caenorhabditis elegans|C\. elegans|\([A-Z][a-z]+ [a-z]{4,}\)|\b[a-z]{3,4}-\d+\b)/).filter(Boolean).map(function (t, i, all) {
      if (/^\(/.test(t)) return el('span', {}, ['(', el('em', {}, t.slice(1, -1)), ')']);
      return /^(Caenorhabditis elegans|C\. elegans|[a-z]{3,4}-\d+)$/.test(t) ? el('em', {}, t) : t;
    });
  }
  function cite(text) {
    var i = text.indexOf('et al.');
    return i < 0 ? [text] : [text.slice(0, i), el('em', {}, 'et al.'), text.slice(i + 6)];
  }
  function mb(x) { return (x / 1e6).toFixed(2) + ' Mb'; }

  // Spread labels at least `gap` apart while staying as close as possible to their targets.
  function spread(want, gap, lo, hi) {
    var blocks = [];
    want.forEach(function (w) {
      blocks.push({ sum: w, n: 1, y: w });
      while (blocks.length > 1) {
        var b = blocks[blocks.length - 1], a = blocks[blocks.length - 2];
        if (b.y - a.y >= (a.n + b.n) / 2 * gap) break;
        a.sum += b.sum; a.n += b.n; a.y = a.sum / a.n; blocks.pop();
      }
      var c = blocks[blocks.length - 1], half = (c.n - 1) / 2 * gap;
      c.y = Math.max(lo + half, Math.min(hi - half, c.y));
    });
    var out = [];
    blocks.forEach(function (b) { for (var i = 0; i < b.n; i++) out.push(b.y + (i - (b.n - 1) / 2) * gap); });
    for (var i = out.length - 2; i >= 0; i--) out[i] = Math.min(out[i], out[i + 1] - gap);
    return out;
  }

  function prepare(data) {
    return data.genes.map(function (g) {
      var all = function (k) { return uniq([].concat.apply([], g.papers.map(function (p) { return p[k]; }))); };
      var traits = uniq([].concat.apply([], g.papers.map(function (p) { return p.phenotype.split(/\s*;\s*/); })).map(function (t) { return t.charAt(0).toUpperCase() + t.slice(1); }));
      var o = {
        gene: g.gene, id: g.wbgene_id, chrom: g.chrom, start: g.start, end: g.end, mid: (g.start + g.end) / 2, papers: g.papers, aliases: g.aliases || [],
        traits: traits, qtv: all('qtv'), origin: all('origin'), strains: all('strains'),
        methods: METHODS.map(function (m) { return m[0]; }).filter(function (m) { return all('methods').indexOf(m) > -1; })
      };
      o.text = [o.gene, o.id, o.chrom].concat(o.aliases, o.traits, o.qtv, o.strains, g.papers.map(function (p) { return p.citation; })).join(' ').toLowerCase();
      return o;
    });
  }

  // data is either one species' map or {key: map}. Tabs appear only when there is more than one.
  function render(root, all) {
    // Sort by the order the sync wrote, since some JSON encoders sort object keys.
    var keys = all.chromosomes ? null : Object.keys(all).sort(function (a, b) { return (all[a].order || 0) - (all[b].order || 0); });
    if (!keys) return one(root, all, null, null);
    if (keys.length === 1) return one(root, all[keys[0]], null, null);
    root.textContent = ''; root.classList.add('qtg-set');
    var strip = el('div', { 'class': 'qtg-tabs', role: 'tablist', 'aria-label': 'Species' });
    var body = el('div', {});
    root.appendChild(strip); root.appendChild(body);
    var panes = {}, drawn = {};
    function show(k, focus) {
      keys.forEach(function (o) {
        var on = o === k;
        panes[o].tab.setAttribute('aria-selected', on);
        panes[o].tab.setAttribute('tabindex', on ? 0 : -1);
        panes[o].pane.hidden = !on;
      });
      if (!drawn[k]) { drawn[k] = true; one(panes[k].pane, all[k], k, panes[k].tab.id); }
      else panes[k].redraw && panes[k].redraw();
      if (location.hash.slice(1) !== k) history.replaceState(null, '', '#' + k);
      if (focus) panes[k].tab.focus();
    }
    keys.forEach(function (k, i) {
      var id = 'qtg-tab-' + k;
      var tab = el('button', { type: 'button', 'class': 'qtg-tab', id: id, role: 'tab', 'aria-selected': 'false', 'aria-controls': 'qtg-pane-' + k, tabindex: '-1' }, el('em', {}, all[k].species));
      var pane = el('div', { 'class': 'qtg-pane', id: 'qtg-pane-' + k, role: 'tabpanel', 'aria-labelledby': id, tabindex: '0', hidden: '' });
      panes[k] = { tab: tab, pane: pane };
      tab.addEventListener('click', function () { show(k, false); });
      tab.addEventListener('keydown', function (e) {
        var d = e.key === 'ArrowRight' ? 1 : e.key === 'ArrowLeft' ? -1 : 0;
        if (d) { e.preventDefault(); show(keys[(i + d + keys.length) % keys.length], true); }
      });
      strip.appendChild(tab); body.appendChild(pane);
    });
    var start = keys.indexOf(location.hash.slice(1)) > -1 ? location.hash.slice(1) : keys[0];
    show(start, false);
    window.addEventListener('hashchange', function () { if (keys.indexOf(location.hash.slice(1)) > -1) show(location.hash.slice(1), false); });
    Object.keys(panes).forEach(function (k) { panes[k].redraw = function () { var e = new Event('resize'); window.dispatchEvent(e); }; });
  }

  function one(root, data, key, tabId) {
    var genes = prepare(data), on = { association: true, linkage: true, BSA: true, candidate: true }, query = '', pinned = null, width = 0, BAR = 34;
    root.textContent = ''; root.classList.add('qtg');

    var bar = el('div', { 'class': 'qtg-bar' });
    METHODS.forEach(function (m) {
      var b = el('button', { type: 'button', 'class': 'qtg-key', 'aria-pressed': 'true' }, [el('i', { style: 'background:var(--qtg-' + m[0] + ')' }), m[1]]);
      b.addEventListener('click', function () { on[m[0]] = !on[m[0]]; b.setAttribute('aria-pressed', on[m[0]]); filter(); });
      bar.appendChild(b);
    });
    var find = el('input', { type: 'search', 'class': 'qtg-find', placeholder: 'Find a gene or trait', 'aria-label': 'Find a gene or trait' });
    find.addEventListener('input', function () { query = find.value.trim().toLowerCase(); filter(); });
    bar.appendChild(find);
    var plot = el('div', { 'class': 'qtg-plot' }), slide = el('div', { 'class': 'qtg-slide' }), tip = el('div', { 'class': 'qtg-tip', hidden: '' });
    var count = el('p', { 'class': 'qtg-note', 'aria-live': 'polite' });
    if (key) root.classList.add('qtg');
    plot.appendChild(slide); plot.appendChild(tip); slide.addEventListener('scroll', function () { if (!tip.hidden) close(); });
    root.appendChild(count); root.appendChild(bar); root.appendChild(plot); root.appendChild(table());

    function visible(g) { return g.methods.some(function (m) { return on[m]; }) && (!query || g.text.indexOf(query) > -1); }
    function filter() {
      var n = 0;
      genes.forEach(function (g) {
        g.show = visible(g); if (g.show) n++;
        [g.label, g.mark, g.row].forEach(function (x) { if (x) x.classList.toggle('is-off', !g.show); });
        if (g.row) g.row.hidden = !g.show;
        if (g.label) g.label.setAttribute('tabindex', g.show ? 0 : -1);
      });
      if (!pinned || !pinned.show) close();
      count.textContent = 'Showing ' + n + ' of ' + genes.length + ' genes.' +
        ' Bold names have a known causal variant. A split band was found by more than one method. Candidate genes were picked from sequence data, not mapped. Positions: ' + data.assembly + '.';
    }

    function light(g, yes) { [g.label, g.mark].forEach(function (x) { if (x) x.classList.toggle('is-on', yes); });
      // Neighbors can share the same pixels: the active band comes to the front, split bands otherwise stay on top.
      if (g.mark && g.mark.parentNode) { if (yes || g.methods.length > 1) g.mark.parentNode.appendChild(g.mark); else if (g.mark.nextSibling) g.mark.parentNode.insertBefore(g.mark, g.mark.parentNode.firstChild); }
    }
    function clear() { genes.forEach(function (g) { light(g, g === pinned); }); }

    function fill(g, pin) {
      var many = g.papers.length > 1;
      tip.textContent = '';
      tip.classList.toggle('is-pinned', pin);
      if (pin) {
        var x = el('button', { type: 'button', 'class': 'qtg-close', 'aria-label': 'Close' }, '\u00d7');
        x.addEventListener('click', function () { var l = g.label; close(); l.focus(); });
        tip.appendChild(x);
      }
      tip.appendChild(el('h4', {}, g.gene));
      tip.appendChild(el('p', { 'class': 'qtg-pos' }, g.chrom + ':' + g.start.toLocaleString('en-US') + '\u2013' + g.end.toLocaleString('en-US') + ' (' + mb(g.mid) + ')'));
      var dl = el('dl');
      [['Also called', rich(g.aliases.join('; '))], ['Trait', many && pin ? '' : rich(g.traits.join('; '))], ['Found by', g.methods.map(function (m) { return LABEL[m]; }).join('; ')],
       ['Variant', g.qtv.join('; ') || 'Not identified'], ['Allele', g.origin.map(function (o) { return o === 'laboratory' ? 'Laboratory-derived' : 'Natural'; }).join('; ')]]
        .forEach(function (r) { if (!r[1].length) return; dl.appendChild(el('dt', {}, r[0])); dl.appendChild(el('dd', {}, r[1])); });
      tip.appendChild(dl);
      tip.appendChild(el('ul', {}, g.papers.map(function (p) {
        return el('li', {}, [pin ? el('a', { href: doi(p), target: '_blank', rel: 'noopener' }, cite(p.citation)) : el('b', {}, cite(p.citation)), el('span', {}, [el('em', {}, p.journal)].concat(pin ? ['. '].concat(rich(many ? p.phenotype.charAt(0).toUpperCase() + p.phenotype.slice(1) : p.title)) : []))]);
      })));
      if (!pin) tip.appendChild(el('p', { 'class': 'qtg-hint' }, g.papers.length > 1 ? 'Click to choose from ' + g.papers.length + ' papers' : 'Click to open the paper'));
      tip.hidden = false;
      var w = plot.clientWidth, tw = tip.offsetWidth, th = tip.offsetHeight, gx = g.x - slide.scrollLeft;
      var left = gx + BAR + 12; if (left + tw > w) left = gx - 12 - tw; if (left < 0) left = Math.max(0, Math.min(w - tw, gx + BAR / 2 - tw / 2));
      tip.style.left = left + 'px';
      tip.style.top = Math.max(0, Math.min(plot.clientHeight - th, g.y - 30)) + 'px';
    }
    function hover(g) { if (pinned) return; clear(); if (g) { light(g, true); fill(g, false); } else tip.hidden = true; }
    function close() { pinned = null; tip.hidden = true; clear(); }
    function pin(g) { pinned = g; clear(); fill(g, true); }
    // One paper: go straight to it. Several papers, or touch (which has no hover): show the card.
    function choose(g, touch) {
      if (g.papers.length > 1 || touch) pin(g);
      else { close(); visit(g.papers[0]); }
    }
    // A clicked link, because sandboxed frames block window.open().
    function visit(p) {
      var a = document.body.appendChild(el('a', { href: doi(p), target: '_blank', rel: 'noopener', hidden: '' }));
      a.click(); a.remove();
    }

    function draw() {
      width = plot.clientWidth; if (!width) return;
      // Always one row. Narrow screens get slimmer bands, then sideways scrolling.
      var full = Math.max(width, NARROWEST), tight = full < 860, axis = tight ? 40 : 46, lead = tight ? 15 : 22;
      BAR = tight ? 24 : 34;
      var cw = (full - axis) / data.chromosomes.length, height = TOP + H + FOOT;
      var longest = Math.max.apply(null, data.chromosomes.map(function (c) { return c.length; })), base = TOP + H;
      var s = svg('svg', { viewBox: '0 0 ' + full + ' ' + height, height: height, style: 'width:' + full + 'px', role: 'group', 'aria-label': 'Validated quantitative trait genes on the ' + (data.species || 'C. elegans') + ' chromosomes' });
      pinned = null; tip.hidden = true;
      var a = svg('g', { 'class': 'qtg-axis', 'aria-hidden': 'true' });
      for (var t = 0; t <= 20; t += 5) {
        var ty = base - t * 1e6 / longest * H;
        a.appendChild(svg('line', { x1: axis - 6, x2: full, y1: ty, y2: ty }));
        a.appendChild(svg('text', { x: axis - 10, y: ty + 4, 'text-anchor': 'end' }, String(t)));
      }
      a.appendChild(svg('text', { 'class': 'qtg-axis-title', x: 0, y: 0, transform: 'translate(11 ' + (TOP + H / 2) + ') rotate(-90)', 'text-anchor': 'middle' }, 'Position (Mb)'));
      s.appendChild(a);
      data.chromosomes.forEach(function (c, i) {
        var x = axis + (i + 1) * cw - BAR - 4, h = c.length / longest * H;
        var mine = genes.filter(function (g) { return g.chrom === c.chrom; }).sort(function (p, q) { return q.mid - p.mid; });
        s.appendChild(svg('rect', { 'class': 'qtg-body', x: x, y: base - h, width: BAR, height: h, rx: 9 }));
        s.appendChild(svg('text', { 'class': 'qtg-name', x: x + BAR / 2, y: base + 22 }, c.chrom));
        mine.forEach(function (g) { g.x = x; g.y = base - g.mid / longest * H; });
        var marks = svg('g', { 'aria-hidden': 'true' }); s.appendChild(marks);
        var ys = spread(mine.map(function (g) { return g.y; }), GAP, base - H + 4, base - 4);
        mine.forEach(function (g, j) {
          var bh = Math.max(5, (g.end - g.start) / longest * H), y0 = g.y - bh / 2, seg = BAR / g.methods.length;
          g.mark = svg('g', { 'class': 'qtg-mark' }, g.methods.map(function (m, k) {
            return svg('rect', { x: x + k * seg, y: y0, width: seg, height: bh, style: 'fill:var(--qtg-' + m + ')' });
          }));
          g.mark.appendChild(svg('rect', { 'class': 'qtg-ring', x: x - 1, y: y0 - 1, width: BAR + 2, height: bh + 2 }));
          if (g.methods.length > 1) marks.appendChild(g.mark); else marks.insertBefore(g.mark, marks.firstChild);
          var tx = x - lead, one = g.papers.length === 1, tw = g.gene.length * 7.6 + 10;
          g.label = svg('a', { 'class': 'qtg-gene' + (g.qtv.length ? ' has-qtv' : ''), href: doi(g.papers[0]), target: '_blank', rel: 'noopener',
            'aria-label': g.gene + ', chromosome ' + c.chrom + ', ' + mb(g.mid) + ', ' + g.traits.join(', ') + '. ' + (one ? 'Opens ' + g.papers[0].citation : g.papers.length + ' papers') }, [
            svg('rect', { 'class': 'qtg-pad', x: tx - tw + 4, y: ys[j] - GAP / 2, width: tw + 14, height: GAP, rx: 3 }),
            svg('text', { x: tx, y: ys[j] + 4.5 }, g.gene),
            svg('path', { d: 'M' + (tx + 3) + ' ' + ys[j] + 'H' + (tx + (tight ? 5 : 7)) + 'L' + (x - 3) + ' ' + g.y + 'H' + x })]);
          if (!one) g.label.setAttribute('role', 'button');
          g.label.addEventListener('pointerenter', function (e) { if (g.show && e.pointerType !== 'touch') hover(g); });
          g.label.addEventListener('pointerleave', function () { hover(null); });
          g.label.addEventListener('focus', function () { if (g.label.matches(':focus-visible')) hover(g); });
          g.label.addEventListener('blur', function () { hover(null); });
          g.label.addEventListener('keydown', function (e) { if (e.key === ' ') { e.preventDefault(); choose(g, false); } });
          g.label.addEventListener('click', function (e) {
            if (!g.show) { e.preventDefault(); return; }
            var touch = e.pointerType === 'touch';
            if (e.metaKey || e.ctrlKey || e.shiftKey) return;
            e.preventDefault(); choose(g, touch);
          });
          s.appendChild(g.label);
        });
        // Bands can be under 5 px apart, so the chromosome picks whichever band is nearest the pointer.
        var hit = svg('rect', { 'class': 'qtg-hit', x: x - 2, y: base - h, width: BAR + 4, height: h, 'aria-hidden': 'true' });
        function near(e) {
          var y = e.clientY - s.getBoundingClientRect().top, best = null, d = 9;
          mine.forEach(function (g) {
            var half = Math.max(2.5, (g.end - g.start) / longest * H / 2), dy = Math.max(0, Math.abs(y - g.y) - half) + Math.abs(y - g.y) / 1000;
            if (g.show && dy < d) { d = dy; best = g; }
          });
          hit.classList.toggle('is-near', !!best); return best;
        }
        hit.addEventListener('pointermove', function (e) { if (e.pointerType !== 'touch') hover(near(e)); });
        hit.addEventListener('pointerleave', function () { hover(null); });
        hit.addEventListener('click', function (e) { var g = near(e); if (g) { e.stopPropagation(); choose(g, e.pointerType === 'touch'); } });
        s.appendChild(hit);
      });
      slide.textContent = ''; slide.appendChild(s); filter();
    }

    function table() {
      var body = el('tbody');
      genes.forEach(function (g) {
        g.row = el('tr', {}, [el('td', {}, g.gene), el('td', {}, g.chrom + ', ' + mb(g.mid)), el('td', {}, g.traits.join('; ')),
          el('td', {}, g.methods.map(function (m) { return LABEL[m]; }).join('; ')), el('td', {}, g.qtv.join('; ') || 'Not identified'),
          el('td', {}, [].concat.apply([], g.papers.map(function (p, i) { return (i ? [el('br')] : []).concat(el('a', { href: doi(p), target: '_blank', rel: 'noopener' }, cite(p.citation))); })))]);
        body.appendChild(g.row);
      });
      return el('details', {}, [el('summary', {}, 'Show as a table'), el('div', { 'class': 'qtg-scroll' }, el('table', {}, [
        el('thead', {}, el('tr', {}, ['Gene', 'Position', 'Trait', 'Found by', 'Variant', 'Paper'].map(function (h) { return el('th', { scope: 'col' }, h); }))), body]))]);
    }

    document.addEventListener('keydown', function (e) { if (e.key === 'Escape' && pinned) { var l = pinned.label; close(); l.focus(); } });
    document.addEventListener('click', function (e) { if (pinned && !tip.contains(e.target) && !pinned.label.contains(e.target)) close(); });
    draw();
    new ResizeObserver(function () { if (plot.clientWidth && plot.clientWidth !== width) draw(); }).observe(plot);
  }

  function start() {
    document.querySelectorAll('[data-qtg-map]').forEach(function (n) {
      if (!n.dataset.src) return;
      fetch(n.dataset.src).then(function (r) { if (!r.ok) throw new Error(r.status); return r.json(); })
        .then(function (d) { render(n, d); })
        .catch(function () { n.textContent = 'The gene map could not be loaded. Reload the page to try again.'; });
    });
  }
  window.QtgMap = { render: render };
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
})();
