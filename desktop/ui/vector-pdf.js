// PDF is a second consumer of the exact SVG produced by VectorSurface.
// This renderer deliberately has no image, HTML, canvas or print fallback.
window.liaVectorPdf = (() => {
  const base = document.currentScript?.src || document.baseURI
  const loads = new Map()
  function script(name) {
    if (!loads.has(name))
      loads.set(name, new Promise((resolve, reject) => {
        const element = document.createElement('script')
        element.src = new URL('vendor/' + name + '.js', base)
        element.onload = resolve
        element.onerror = () => {
          loads.delete(name)
          reject(new Error('Could not load ' + name))
        }
        document.head.append(element)
      }))
    return loads.get(name)
  }
  const value = (node, key) => Number(node.getAttribute(key))
  function transform(doc, node) {
    for (const [, op, args] of (node.getAttribute('transform') || '').matchAll(/(translate|rotate)\(([^)]+)\)/g)) {
      const coords = args.split(/\s+/).map(Number)
      if (op === 'translate') doc.translate(...coords)
      else doc.rotate(coords[0])
    }
  }
  function color(node, mode) {
    const css = node.getAttribute(mode)
    if (/^#[a-f0-9]{3,6}$/i.test(css)) return css
    const match = /^rgb\((\d+),\s*(\d+),\s*(\d+)\)$/.exec(css)
    if (!match) throw new Error('Unsupported vector color ' + css)
    return match.slice(1).map(Number)
  }
  async function fonts(doc, svg) {
    const requested = svg.querySelector('text')?.getAttribute('font-family')
    const faces = []
    const missing = new Set([...svg.querySelectorAll('text')].flatMap(n => Array.from(n.textContent)))
    function register(bytes, face) {
      const name = 'plot' + faces.length
      doc.registerFont(name, bytes, face).font(name)
      const font = doc._font.font
      const supports = c => font.hasGlyphForCodePoint(c.codePointAt(0))
      faces.push({ name, supports })
      for (const c of missing) if (supports(c)) missing.delete(c)
    }
    if (requested && window.lia?.plotFont) {
      const fallback = ['Microsoft YaHei', 'Segoe UI', 'Nirmala UI', 'Malgun Gothic', 'Meiryo',
        'SimSun', 'Segoe UI Symbol', 'Myanmar Text', 'Ebrima']
      for (const family of new Set([requested, ...fallback])) {
        if (!missing.size) break
        const local = await window.lia.plotFont(family)
        if (local) register(new Uint8Array(local.bytes), local.face)
      }
    }
    if (missing.size || !faces.length) {
      await script('noto-sc')
      register(Uint8Array.from(atob(window.liaNotoSC), c => c.charCodeAt(0)))
    }
    if (missing.size) throw new Error('PDF · ' + window.liaLocale.translate('ui.font') + ' · ' +
      [...missing].slice(0, 8).map(c => 'U+' + c.codePointAt(0).toString(16).toUpperCase()).join(' '))
    return faces
  }
  function text(doc, el, faces) {
    const runs = []
    for (const c of el.textContent) {
      const { name } = faces.find(f => f.supports(c))
      if (runs.at(-1)?.name !== name) runs.push({ name, str: '' })
      runs.at(-1).str += c
    }
    doc.fontSize(value(el, 'font-size'))
    let width = 0
    for (const run of runs) {
      run.width = doc.font(run.name).widthOfString(run.str)
      width += run.width
    }
    if (!width) return
    const length = value(el, 'textLength') || width
    const fraction = { middle: 0.5, end: 1 }[el.getAttribute('text-anchor')] || 0
    doc.translate(value(el, 'x') - fraction * length, value(el, 'y')).scale(length / width, 1)
    doc.fillColor(color(el, 'fill'), value(el, 'fill-opacity'))
    let x = 0
    for (const run of runs) {
      doc.font(run.name).text(run.str, x, 0, { lineBreak: false, baseline: 'alphabetic' })
      x += run.width
    }
  }
  function draw(doc, el, faces, clips) {
    const get = key => el.getAttribute(key)
    if (el.localName === 'defs') return
    doc.save()
    if (el.localName === 'g') {
      const clip = clips.get(get('clip-path'))
      if (!clip) throw new Error('Unknown vector clip')
      transform(doc, clip)
      doc.path(clip.getAttribute('d')).clip()
      // VectorSurface writes absolute clip transforms, independent of each item.
      for (const [, op, args] of [...(clip.getAttribute('transform') || '').matchAll(/(translate|rotate)\(([^)]+)\)/g)].reverse()) {
        const coords = args.split(/\s+/).map(n => -Number(n))
        if (op === 'translate') doc.translate(...coords)
        else doc.rotate(coords[0])
      }
      for (const child of el.children) draw(doc, child, faces, clips)
    } else {
      transform(doc, el)
      if (el.localName === 'text') text(doc, el, faces)
      else {
        if (el.localName === 'rect')
          doc.rect(...['x', 'y', 'width', 'height'].map(k => value(el, k)))
        else if (el.localName === 'path') doc.path(get('d'))
        else throw new Error('Unsupported vector object ' + el.localName)
        if (get('stroke')) {
          doc.lineWidth(value(el, 'stroke-width')).lineCap(get('stroke-linecap')).lineJoin(get('stroke-linejoin'))
          if (get('stroke-dasharray')) doc.dash(get('stroke-dasharray').split(' ').map(Number))
          doc.strokeColor(color(el, 'stroke'), value(el, 'stroke-opacity')).stroke()
        } else doc.fillColor(color(el, 'fill'), value(el, 'fill-opacity')).fill()
      }
    }
    doc.restore()
  }
  return async function vectorPdf(source) {
    const svg = new DOMParser().parseFromString(source, 'image/svg+xml').documentElement
    if (svg.localName !== 'svg' || svg.querySelector('parsererror, image, foreignObject'))
      throw new Error('Invalid SVG')
    await script('pdfkit')
    const size = ['width', 'height'].map(key => value(svg, key) * 72 / 96)
    if (size.some(n => !(n > 0 && n <= 14400))) throw new Error('Invalid PDF page size')
    const doc = new window.PDFDocument({ size, margin: 0, compress: true })
    const parts = []
    const ready = new Promise((resolve, reject) => {
      doc.on('data', bytes => parts.push(bytes))
      doc.on('error', reject)
      doc.on('end', resolve)
    })
    const faces = await fonts(doc, svg)
    const clips = new Map([...svg.querySelectorAll('clipPath')].map(c => ['url(#' + c.id + ')', c.firstElementChild]))
    doc.scale(72 / 96)
    let last = performance.now()
    for (const child of svg.children) {
      draw(doc, child, faces, clips)
      if (performance.now() - last > 60) {
        await new Promise(resolve => setTimeout(resolve, 0))
        last = performance.now()
      }
    }
    doc.end()
    await ready
    return new Uint8Array(await new Blob(parts).arrayBuffer())
  }
})()
