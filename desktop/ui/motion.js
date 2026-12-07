;(() => {
  const { refreshStatic, translate } = window.liaLocale
  const busyLabels = new Map()
  function tabIndicator(list, indicatorClass = 'tab-indicator') {
    if (!list) return () => {}
    const indicator = document.createElement('i')
    indicator.className = indicatorClass
    indicator.setAttribute('aria-hidden', 'true')
    list.prepend(indicator)
    let ready = false
    let geometry = ''
    function place() {
      const tab = list.querySelector('[aria-selected=true], [aria-pressed=true]')
      if (!tab || !tab.offsetWidth) return
      const { offsetWidth: width, offsetHeight: height, offsetLeft: x, offsetTop: y } = tab
      const next = [width, height, x, y].join(',')
      if (next === geometry) return
      geometry = next
      indicator.style.width = width + 'px'
      indicator.style.height = height + 'px'
      indicator.style.transform = 'translate(' + x + 'px,' + y + 'px)'
      list.classList.add('has-tab-indicator')
      if (!ready) {
        ready = true
        requestAnimationFrame(() => indicator.classList.add('motion-ready'))
      }
    }
    place()
    new ResizeObserver(place).observe(list)
    return place
  }

  function busyButton(button, labelKey) {
    const content = [...button.childNodes]
    const signal = document.createElement('span')
    signal.className = 'motion-signal'
    signal.setAttribute('aria-hidden', 'true')
    for (let index = 0; index < 4; index++) signal.append(document.createElement('i'))
    button.setAttribute('aria-busy', 'true')
    const label = document.createTextNode(translate(labelKey))
    busyLabels.set(label, labelKey)
    button.replaceChildren(signal, label)
    return () => {
      busyLabels.delete(label)
      button.removeAttribute('aria-busy')
      button.replaceChildren(...content)
      refreshStatic(button)
    }
  }

  function refreshLanguage() {
    for (const [label, key] of busyLabels) label.nodeValue = translate(key)
  }

  function confirm(surface) {
    surface
      .getAnimations()
      .filter((animation) => animation.id === 'lia-confirm')
      .forEach((animation) => animation.cancel())
    if (matchMedia('(prefers-reduced-motion: reduce)').matches) return
    const animation = surface.animate(
      [
        { opacity: 0.72, transform: 'translateY(3px)' },
        { opacity: 1, transform: 'translateY(0)' },
      ],
      { duration: 220, easing: 'cubic-bezier(.24, 0, .34, 1)' }
    )
    animation.id = 'lia-confirm'
  }

  function copied(button, label = translate('feedback.copied')) {
    if (!button) return
    clearTimeout(button._copyTimer)
    if (button._copyOriginal == null) button._copyOriginal = button.textContent
    button.textContent = label
    confirm(button)
    button._copyTimer = setTimeout(() => {
      button.textContent = button._copyOriginal
      button._copyOriginal = null
      refreshStatic(button)
    }, 1500)
  }

  function tierSample(left, width, x, count = 4) {
    if (
      ![left, width, x].every(Number.isFinite) ||
      width <= 0 ||
      !Number.isSafeInteger(count) ||
      count < 2
    )
      return null
    const phase = Math.min(1, Math.max(0, (x - left) / width))
    return { phase, index: Math.round(phase * (count - 1)) }
  }
  function nudge(node, id, frames, duration) {
    if (!node) return
    node
      .getAnimations()
      .filter((a) => a.id === id)
      .forEach((a) => a.cancel())
    if (matchMedia('(prefers-reduced-motion: reduce)').matches) return
    const anim = node.animate(frames, { duration, easing: 'cubic-bezier(.22,.67,.32,1)' })
    anim.id = id
  }
  function tierTick(badge, tick) {
    nudge(badge, 'lia-tier-badge', [{ opacity: 0.78 }, { opacity: 1 }], 135)
    nudge(tick, 'lia-tier-tick', [{ scale: 1 }, { scale: 1.26, offset: 0.35 }, { scale: 1 }], 165)
  }
  function taskSent(button) {
    nudge(
      button?.querySelector('.ico'),
      'lia-task-send',
      [
        { translate: '0 0', opacity: 1 },
        { translate: '0 -7px', opacity: 0.53, offset: 0.42 },
        { translate: '0 2px', opacity: 0.82, offset: 0.62 },
        { translate: '0 0', opacity: 1 },
      ],
      360
    )
  }
  window.liaMotion = {
    tabIndicator,
    busyButton,
    confirm,
    copied,
    refreshLanguage,
    tierSample,
    tierTick,
    taskSent,
  }
})()
