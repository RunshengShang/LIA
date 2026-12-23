window.VectorSurface = (() => {
  const esc = (s) =>
    String(s).replace(
      /[&<>"']/g,
      (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&apos;' })[c]
    )
  const number = (n) => (Number.isFinite(n) ? Number(n.toFixed(5)) : 0)
  function paint(value) {
    const rgba = /^rgba\((.+),([.0-9]+)\)$/.exec(value)
    return rgba ? ['rgb(' + rgba[1] + ')', rgba[2]] : [value, 1]
  }
  return class VectorSurface {
    constructor(width, height, style) {
      this.width = width
      this.height = height
      this.style = style
      this.metrics = document.createElement('canvas').getContext('2d')
      this.isVector = true
      this.items = []
      this.defs = []
      this.path = []
      this.stack = []
      this.state = {
        fillStyle: '#000',
        strokeStyle: '#000',
        lineWidth: 1,
        lineJoin: 'miter',
        lineCap: 'butt',
        font: '11px sans-serif',
        textAlign: 'left',
        transform: '',
        clips: [],
        dash: [],
      }
    }
    get fillStyle() {
      return this.state.fillStyle
    }
    set fillStyle(value) {
      this.state.fillStyle = value
    }
    get strokeStyle() {
      return this.state.strokeStyle
    }
    set strokeStyle(value) {
      this.state.strokeStyle = value
    }
    get lineWidth() {
      return this.state.lineWidth
    }
    set lineWidth(value) {
      this.state.lineWidth = value
    }
    set lineJoin(value) {
      this.state.lineJoin = value
    }
    set lineCap(value) {
      this.state.lineCap = value
    }
    get font() {
      return this.state.font
    }
    set font(value) {
      this.state.font = value
    }
    get textAlign() {
      return this.state.textAlign
    }
    set textAlign(value) {
      this.state.textAlign = value
    }
    save() {
      this.stack.push({ ...this.state })
    }
    restore() {
      this.state = this.stack.pop() || this.state
    }
    translate(x, y) {
      this.state.transform += ' translate(' + number(x) + ' ' + number(y) + ')'
    }
    rotate(rad) {
      this.state.transform += ' rotate(' + number((rad * 180) / Math.PI) + ')'
    }
    setLineDash(value) {
      this.state.dash = value
    }
    beginPath() {
      this.path = []
    }
    moveTo(x, y) {
      this.path.push('M' + number(x) + ' ' + number(y))
    }
    lineTo(x, y) {
      this.path.push('L' + number(x) + ' ' + number(y))
    }
    bezierCurveTo(...args) {
      this.path.push('C' + args.map(number).join(' '))
    }
    closePath() {
      this.path.push('Z')
    }
    rect(x, y, w, h) {
      this.path.push(
        'M' +
          number(x) +
          ' ' +
          number(y) +
          ' h' +
          number(w) +
          ' v' +
          number(h) +
          ' h' +
          number(-w) +
          ' Z'
      )
    }
    transform() {
      return this.state.transform ? ' transform="' + this.state.transform.trim() + '"' : ''
    }
    push(content) {
      for (const id of [...this.state.clips].reverse())
        content = '<g clip-path="url(#' + id + ')">' + content + '</g>'
      this.items.push(content)
    }
    clip() {
      const id = 'crop' + this.defs.length
      this.defs.push(
        '<clipPath id="' +
          id +
          '"><path d="' +
          this.path.join(' ') +
          '"' +
          this.transform() +
          '/></clipPath>'
      )
      this.state.clips = [...this.state.clips, id]
    }
    attributes(type, value) {
      const [rgb, opacity] = paint(value)
      let text = ' ' + type + '="' + esc(rgb) + '" ' + type + '-opacity="' + opacity + '"'
      if (type === 'stroke') {
        text += ' stroke-width="' + number(this.state.lineWidth * this.style.width) + '"'
        text +=
          ' stroke-linejoin="' +
          esc(this.state.lineJoin) +
          '" stroke-linecap="' +
          esc(this.state.lineCap) +
          '"'
        if (this.state.dash.length) text += ' stroke-dasharray="' + this.state.dash.join(' ') + '"'
      }
      return text
    }
    fill() {
      this.push(
        '<path d="' +
          this.path.join(' ') +
          '"' +
          this.attributes('fill', this.state.fillStyle) +
          this.transform() +
          '/>'
      )
    }
    stroke() {
      this.push(
        '<path d="' +
          this.path.join(' ') +
          '" fill="none"' +
          this.attributes('stroke', this.state.strokeStyle) +
          this.transform() +
          '/>'
      )
    }
    fillRect(x, y, w, h) {
      this.push(
        '<rect x="' +
          number(x) +
          '" y="' +
          number(y) +
          '" width="' +
          number(w) +
          '" height="' +
          number(h) +
          '"' +
          this.attributes('fill', this.state.fillStyle) +
          this.transform() +
          '/>'
      )
    }
    strokeRect(x, y, w, h) {
      this.push(
        '<rect x="' +
          number(x) +
          '" y="' +
          number(y) +
          '" width="' +
          number(w) +
          '" height="' +
          number(h) +
          '" fill="none"' +
          this.attributes('stroke', this.state.strokeStyle) +
          this.transform() +
          '/>'
      )
    }
    get fontSize() {
      const originalSize = Number(/\b(\d+(?:\.\d+)?)px/.exec(this.state.font)?.[1] || 11)
      return Number(((this.style.size * originalSize) / 11).toFixed(2))
    }
    measureText(text) {
      // Measure glyph advances only. Both SVG and PDF retain live text.
      this.metrics.font = this.fontSize + 'px "' + this.style.font.replace(/["\\]/g, '') + '", sans-serif'
      return this.metrics.measureText(String(text))
    }
    fillText(text, x, y, maxWidth) {
      const size = this.fontSize
      const anchor =
        { left: 'start', right: 'end', center: 'middle' }[this.state.textAlign] || 'start'
      const measured = this.measureText(text).width
      const advance = Number.isFinite(maxWidth) ? Math.min(measured, maxWidth) : measured
      const length = advance > 0
        ? ' textLength="' + number(advance) + '" lengthAdjust="spacingAndGlyphs"'
        : ''
      this.push(
          '<text xml:space="preserve" x="' +
          number(x) +
          '" y="' +
          number(y) +
          '" font-family="' +
          esc(this.style.font) +
          '" font-size="' +
          size +
          '"' +
          (this.state.font.includes('bold') ? ' font-weight="bold"' : '') +
          ' text-anchor="' +
          anchor +
          '"' +
          length +
          this.attributes('fill', this.state.fillStyle) +
          this.transform() +
          '>' +
          esc(text) +
          '</text>'
      )
    }
    density(bins, grid, x, y, w, h, orientation, alpha, palette) {
      let max = 1
      for (const cell of bins)
        if (!orientation || cell.s === orientation) max = Math.max(max, cell.w)
      const paths = new Map(),
        dx = w / grid,
        dy = h / grid
      for (const cell of bins) {
        if (orientation && cell.s !== orientation) continue
        const opacity =
          Math.round(
            24 *
              alpha *
              Math.min(
                1,
                palette.strength * (0.045 + 0.79 * (Math.log1p(cell.w) / Math.log1p(max)) ** 2.45)
              )
          ) / 24
        if (!opacity) continue
        const key = cell.s + ',' + opacity
        if (!paths.has(key)) paths.set(key, [])
        paths
          .get(key)
          .push(
            'M' +
              number(x + cell.x * dx) +
              ' ' +
              number(y + (grid - 1 - cell.y) * dy) +
              ' h' +
              number(dx) +
              ' v' +
              number(dy) +
              ' h' +
              number(-dx) +
              ' z'
          )
      }
      for (const [key, segments] of paths) {
        const [s, a] = key.split(',')
        this.push(
          '<path d="' +
            segments.join('') +
            '" fill="' +
            (s === '1' ? palette.forward : palette.reverse) +
            '" fill-opacity="' +
            a +
            '"' +
            this.transform() +
            '/>'
        )
      }
    }
    svg() {
      return (
        '<svg xmlns="http://www.w3.org/2000/svg" width="' +
        this.width +
        '" height="' +
        this.height +
        '" viewBox="0 0 ' +
        this.width +
        ' ' +
        this.height +
        '">' +
        '<defs>' +
        this.defs.join('') +
        '</defs>' +
        this.items.join('') +
        '</svg>'
      )
    }
  }
})()
