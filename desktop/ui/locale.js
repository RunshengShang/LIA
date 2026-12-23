;(() => {
  const dictionaries =
    typeof module === 'object'
      ? {
          'zh-CN': require('./i18n/zh-CN.js'),
          en: require('./i18n/en.js'),
        }
      : globalThis.liaMessages
  const defaultLanguage = 'en'
  const layoutLanguage = 'zh-CN'
  const source = dictionaries[layoutLanguage]
  const names = { 'zh-CN': '中文', en: 'English' }
  const languages = ['en', ...Object.keys(dictionaries).filter((code) => code !== 'en')]
  function installPacks(packs) {
    for (const { code, name, messages } of packs) {
      if (!Object.hasOwn(dictionaries, code)) languages.push(code)
      dictionaries[code] = messages
      names[code] = name
    }
  }
  if (typeof module === 'object') {
    installPacks(
      require('./i18n/pack-loader.cjs').readPacks([require('node:path').join(__dirname, 'i18n')])
    )
  } else {
    installPacks(globalThis.lia?.localePacks?.() ?? [])
  }
  function populateLanguages() {
    const select = document.getElementById('interface-language')
    if (!select) return
    for (const code of languages) {
      const option = document.createElement('option')
      option.value = option.lang = code
      option.textContent = names[code]
      select.append(option)
    }
  }
  let current = defaultLanguage
  const getLanguage = () => current
  const bindings = []
  const attributes = ['aria-label', 'title', 'placeholder', 'alt', 'data-drop-label', 'data-empty']
  // Use the original Chinese text for layout. The translation is drawn over that space.
  const labelVariants = new Map()
  const fitQueue = new Set()
  let fitFrame
  const variant = (value, language) =>
    language === current ? value : (labelVariants.get(value)?.[language] ?? value)
  const format = (template, values, language) =>
    values.length
      ? template.replace(/\{(\d+)\}/g, (_, index) => String(variant(values[index], language)))
      : template

  function remember(text, render) {
    if (typeof document !== 'undefined') {
      const alternatives = Object.fromEntries(
        languages.map((language) => [language, render(language)])
      )
      if (new Set(Object.values(alternatives)).size > 1) {
        if (labelVariants.size >= 1600 && !labelVariants.has(text))
          labelVariants.delete(labelVariants.keys().next().value)
        labelVariants.set(text, alternatives)
      }
    }
    return text
  }

  function translate(key, ...values) {
    if (typeof key !== 'string') return key
    if (!Object.hasOwn(source, key)) return format(key, values, current)
    const render = (language) =>
      format(dictionaries[language][key] ?? source[key], values, language)
    return remember(render(current), render)
  }

  function joinLabels(parts, separator) {
    const render = (language) => parts.map((part) => variant(part, language)).join(separator)
    return remember(render(current), render)
  }

  function labelNode(value) {
    const text = String(value ?? '')
    const original = labelVariants.get(text)?.[layoutLanguage]
    if (current === layoutLanguage || !original || original === text)
      return document.createTextNode(text)
    const label = document.createElement('bdi')
    label.className = 'i18n-label'
    label.lang = layoutLanguage
    label.dataset.original = original
    const visible = document.createElement('bdi')
    visible.className = 'i18n-text'
    visible.lang = current
    visible.textContent = text
    label.append(visible)
    fitQueue.add(label)
    scheduleLabelFit()
    return label
  }

  function setText(element, value) {
    const text = String(value ?? '')
    if (
      element.matches('option, textarea, select, .user-msg') ||
      element.closest('.settings-button, .settings-dialog, #tools-home, #utility-fasta')
    )
      element.textContent = text
    else element.replaceChildren(labelNode(text))
    return value
  }

  function setLanguage(value) {
    current = languages.includes(value) ? value : defaultLanguage
    if (typeof document === 'undefined') return
    document.documentElement.lang = current
    refreshStatic()
    originalSelectWidths()
  }

  function refreshStatic(root) {
    for (const binding of bindings) {
      if (root && !root.contains(binding.element)) continue
      if (binding.read() !== binding.previous) continue
      binding.previous = translate(binding.key)
      binding.write(binding.previous)
    }
  }

  function originalSelectWidths() {
    for (const select of document.querySelectorAll('select[data-i18n-original-width]')) {
      select.style.removeProperty('inline-size')
      if (current === layoutLanguage || !select.getClientRects().length) continue
      const probe = select.cloneNode(true)
      probe.removeAttribute('id')
      probe.style.cssText =
        'position:absolute; visibility:hidden; inline-size:max-content; pointer-events:none'
      for (const option of probe.options)
        option.textContent = source[option.dataset.i18n] ?? option.textContent
      select.after(probe)
      const width = probe.getBoundingClientRect().width
      probe.remove()
      if (width) select.style.inlineSize = width + 'px'
    }
  }

  function labelFit(label, measure) {
    if (!label.isConnected || label.closest('[data-flow-i18n]') || !label.getClientRects().length)
      return
    const text = label.firstElementChild
    const guide = label.getBoundingClientRect()
    if (!guide.width) return
    const originalStyle = getComputedStyle(label)
    const visibleStyle = getComputedStyle(text)
    const fontSize = parseFloat(originalStyle.fontSize)
    const lineHeight = parseFloat(originalStyle.lineHeight) || fontSize * 1.2
    const centerY = guide.top + guide.height / 2
    let owner = label.parentElement
    while (
      owner.parentElement &&
      !owner.matches('button, summary, input, select, td, th') &&
      getComputedStyle(owner).overflowX === 'visible' &&
      (getComputedStyle(owner).display === 'inline' ||
        (owner.matches('span, b, small, strong, label') &&
          owner.getBoundingClientRect().width <= guide.width + 2))
    )
      owner = owner.parentElement
    const ownerRect = owner.getBoundingClientRect()
    const ownerStyle = getComputedStyle(owner)
    const control = owner.matches('button, summary')
    const padding = (side) => {
      const size = parseFloat(ownerStyle[side]) || 0
      return control ? Math.min(5, size) : size
    }
    let left = Math.min(guide.left, ownerRect.left + padding('paddingLeft'))
    let right = Math.max(guide.right, ownerRect.right - padding('paddingRight'))
    let neighbors = false
    for (let child = label; child !== owner; child = child.parentElement) {
      for (const sibling of child.parentElement.children) {
        if (sibling === child) continue
        const box = sibling.getBoundingClientRect()
        if (!box.width || box.top > centerY || box.bottom < centerY) continue
        if (box.right <= guide.left + 0.5) {
          left = Math.max(left, box.right + 4)
          neighbors = true
        }
        if (box.left >= guide.right - 0.5) {
          right = Math.min(right, box.left - 4)
          neighbors = true
        }
      }
    }
    const width = Math.max(guide.width, right - left)
    const centered =
      ownerStyle.textAlign === 'center' ||
      (control && !neighbors && ownerStyle.justifyContent === 'center')
    const lines = Math.max(1, Math.round(guide.height / lineHeight))
    const font = `${visibleStyle.fontWeight} ${fontSize}px ${visibleStyle.fontFamily}`
    measure.font = font
    const textWidth = measure.measureText(text.textContent).width
    const ratio = Math.min(1, (width * lines * 0.97) / (textWidth || 1))
    const size = Math.max(Math.min(fontSize, 10.5), fontSize * ratio)
    return {
      label,
      text,
      left: left - guide.left,
      width,
      size,
      lineHeight,
      lines,
      centered,
      truncated: (textWidth * size) / fontSize > width * lines,
    }
  }

  function scheduleLabelFit(all = false) {
    if (current === layoutLanguage) return
    if (all) for (const label of document.querySelectorAll('.i18n-label')) fitQueue.add(label)
    if (fitFrame) return
    fitFrame = requestAnimationFrame(() => {
      fitFrame = null
      const measure = document.createElement('canvas').getContext('2d')
      const fits = [...fitQueue].map((label) => labelFit(label, measure)).filter(Boolean)
      fitQueue.clear()
      for (const {
        label,
        text,
        left,
        width,
        size,
        lineHeight,
        lines,
        centered,
        truncated,
      } of fits) {
        text.style.left = left + 'px'
        text.style.width = width + 'px'
        text.style.fontSize = size + 'px'
        text.style.lineHeight = lineHeight + 'px'
        text.style.maxHeight = lines * lineHeight + 'px'
        text.style.textAlign = centered ? 'center' : 'left'
        text.style.whiteSpace = lines > 1 ? 'normal' : 'nowrap'
        if (truncated) label.title = text.textContent
        else label.removeAttribute('title')
      }
    })
  }

  const placeholders = /\{(\d+)\}/g
  const escape = (text) => text.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')
  // Backend diagnostics emitted as literal Chinese rather than locale keys.
  // Match only known application strings, not filenames, task names, or SSH output.
  const s93EnglishDiagnostics = new Map([
    ['构链模块目前只在本机运行。', 'Chaining runs locally only.'],
    ['构链模块未生成完整结果。', 'The chaining module did not produce complete results.'],
    ['构链模块不可用，请重新选择或导入原来的版本。', 'Select or import the original chaining module version again.'],
    ['构链模块包含无效文件。', 'The chaining module contains an invalid file.'],
    ['构链程序头无效。', 'Invalid chaining executable header.'],
    ['构链程序不是 Windows x64 PE。', 'Chaining requires a Windows x64 PE file.'],
    ['构链程序不是可运行的 Windows x64 PE。', 'Chaining requires an executable Windows x64 PE file.'],
    ['构链程序不是 Linux x86-64 ELF。', 'Chaining requires a Linux x86-64 ELF executable.'],
    ['构链程序不是当前架构的 macOS 可执行文件。', 'The macOS chaining executable does not match this CPU architecture.'],
    ['当前平台不支持此独立构链模块。', 'This platform does not support the standalone chaining module.'],
    ['构链模块需要当前平台、ABI 1 清单和有效的版本号。', 'The chaining module must match this platform and have an ABI 1 manifest and a valid version.'],
    ['未知的构链模块。', 'Unknown chaining module.'],
    ['构链模块内容已变化，请重新导入原版本。', 'The chaining module changed. Import the original version again.'],
    ['构链模块版本与原任务不符。', 'The chaining module version differs from the original run.'],
    ['导入时构链模块文件已变化。', 'The chaining module changed during import.'],
    ['UCSC best-chain 只能在本机构建比对链。', 'UCSC best-chain can only run chaining jobs locally.'],
    ['UCSC best-chain 仅用于构建比对链。', 'UCSC best-chain is only available for chaining.'],
    ['请选择 .maf 或 .maf.gz 文件。', 'Choose a .maf or .maf.gz file.'],
    ['只能导出本机任务的命令。', 'Command export is available only for local tasks.'],
    [
      'LIA Adaptive 构链暂不支持导出重跑命令。',
      'Rerun command export is not available for LIA Adaptive chaining.',
    ],
    [
      'UCSC 构链尚不支持导出重跑命令。',
      'Rerun command export is not available for UCSC chaining.',
    ],
    ['无效的下游分析档位。', 'Invalid downstream analysis preset.'],
    ['LIA1.0.0 下游启动器缺失或无效。', 'The LIA1.0.0 downstream launcher is missing or invalid.'],
    ['LIA1.0.0 下游启动器校验失败。', 'The LIA1.0.0 downstream launcher failed verification.'],
    ['原生下游内核版本不匹配。', 'The native downstream engine version does not match.'],
    [
      '原始比对记录中的档位与下游请求不一致。',
      'The raw alignment preset does not match the downstream request.',
    ],
    [
      '原生 Windows LIA1.0.0 下游失败，请查看运行日志。',
      'The native Windows LIA1.0.0 downstream engine failed. See the run log.',
    ],
    ['LIA1.0.0 下游统计不一致。', 'The LIA1.0.0 downstream statistics are inconsistent.'],
    ['MAF 坐标无效。', 'Invalid MAF coordinates.'],
    [
      'MAF 坐标超出下游支持的范围。',
      'MAF coordinates exceed the downstream engine’s supported range.',
    ],
    [
      'MAF 序列标识无法唯一匹配到选中的 FASTA。',
      'A MAF sequence ID does not match exactly one record in the selected FASTA files.',
    ],
    ['MAF 序列行无效。', 'Invalid MAF sequence row.'],
    [
      'MAF 坐标或序列长度与选中的 FASTA 不一致。',
      'MAF coordinates or sequence lengths do not match the selected FASTA files.',
    ],
    ['MAF 两行的对齐列数不一致。', 'The MAF rows have different numbers of alignment columns.'],
    ['MAF 含有双缺口列。', 'The MAF contains a column with gaps in both sequences.'],
    ['MAF 区块没有双侧匹配列。', 'The MAF block has no columns with bases on both sides.'],
    [
      'MAF 区块分值超出下游范围。',
      'The MAF block score is outside the downstream engine’s supported range.',
    ],
    ['仅接受独立 MAF 或 MAF.gz 文件。', 'Choose a standalone .maf or .maf.gz file.'],
    [
      'MAF 输入为空或序列组合过多。',
      'The MAF is empty or contains too many sequence combinations.',
    ],
    ['仅支持严格的双序列 MAF 区块。', 'Each MAF block must contain exactly two sequences.'],
    ['无法读取 MAF 区块。', 'Could not read the MAF block.'],
    ['MAF 没有可分析的双序列区块。', 'The MAF has no usable two-sequence blocks.'],
    ['下游分析设置无效。', 'Invalid downstream analysis settings.'],
    [
      'LIA1.0.0 下游失败，请查看运行日志。',
      'LIA1.0.0 downstream analysis failed. See the run log.',
    ],
    ['LIA1.0.0 下游结果不完整。', 'The LIA1.0.0 downstream output is incomplete.'],
    ['LIA1.0.0 下游模式与请求不一致。', 'The LIA1.0.0 downstream mode does not match the request.'],
    ['下游结果目录已存在。', 'The downstream output folder already exists.'],
    ['无法读取 Linux CPU 亲和性。', 'Could not read Linux CPU affinity.'],
    ['无效的 Linux CPU 范围。', 'Invalid Linux CPU range.'],
    ['内置比对器需要 Linux x86-64。', 'The bundled aligner requires Linux x86-64.'],
    ['Linux 内置比对器版本不匹配。', 'The bundled Linux aligner version does not match.'],
    ['Linux 内置比对器未就绪。', 'The bundled Linux aligner is not ready.'],
    ['Linux 内核未生成完整结果。', 'The Linux engine did not produce complete output.'],
    [
      '这次 UCSC 构链没有可加载的配对链。请打开结果目录查看状态和参数。',
      'This UCSC run produced no loadable chain. Open the results folder to review its status and parameters.',
    ],
    ['此结果不包含该文件。', 'This result does not contain that file.'],
  ])
  // Some saved job errors predate the Chaining label. Only remap whole
  // application diagnostics. Never rewrite a filename, task title or log line.
  const chainingAliases = new Map([
    ['这次任务尚无归一化结果', 'desktop.thisRunHasNoNormalizedResultYet'],
    ['无效的归一化方式', 'engineErrors.invalidNormalizationMode'],
    ['LIA Adaptive 下游暂不支持导出重跑命令。', 'LIA Adaptive 构链暂不支持导出重跑命令。'],
    ['Normalization runs locally only.', '构链模块目前只在本机运行。'],
    ['Rerun command export is not available for LIA Adaptive normalization.', 'LIA Adaptive 构链暂不支持导出重跑命令。'],
    ['Rerun command export is not available for UCSC normalization.', 'UCSC 构链尚不支持导出重跑命令。'],
    ['UCSC best-chain is local normalization only.', 'UCSC best-chain 只能在本机构建比对链。'],
    ['UCSC best-chain is available only for normalization.', 'UCSC best-chain 仅用于构建比对链。'],
  ])
  for (const [zh, en] of s93EnglishDiagnostics) {
    if (zh.includes('构链')) chainingAliases.set(zh.replace('构链', '归一化'), zh)
    if (en.startsWith('UCSC best-chain ')) chainingAliases.set(en, zh)
  }
  let sourceKeys
  let templates
  function translateMessage(value) {
    const original = String(value ?? '').replace(
      /^Error invoking remote method '[^']+': Error: /,
      ''
    )
    const message = current === layoutLanguage || current === 'en'
      ? chainingAliases.get(original) ?? original
      : original
    if (Object.hasOwn(source, message)) return translate(message)
    if (current === layoutLanguage || !/\p{Script=Han}/u.test(message)) return message
    sourceKeys ??= new Map(Object.entries(source).map(([key, text]) => [text, key]))
    if (sourceKeys.has(message)) return translate(sourceKeys.get(message))
    if (current === 'en' && s93EnglishDiagnostics.has(message))
      return s93EnglishDiagnostics.get(message)
    templates ??= Object.entries(source)
      .filter(([, text]) => /\{\d+\}/.test(text))
      .map(([key, text]) => {
        const indices = [...text.matchAll(placeholders)].map((match) => Number(match[1]))
        const parts = text.split(/\{\d+\}/).map(escape)
        return { key, indices, pattern: new RegExp('^' + parts.join('(.+?)') + '$', 's') }
      })
    for (const { key, indices, pattern } of templates) {
      const match = pattern.exec(message)
      if (match) {
        const args = []
        for (const [index, value] of indices.entries()) args[value] = match[index + 1]
        return translate(key, ...args)
      }
    }
    return message
  }

  function bindStaticLabels() {
    const bind = (element, key, read, write) => {
      bindings.push({ element, key, previous: read(), read, write })
    }
    for (const element of document.querySelectorAll('[data-i18n]')) {
      bind(
        element,
        element.dataset.i18n,
        () => element.textContent,
        (value) => setText(element, value)
      )
    }
    const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_COMMENT)
    for (let slot = walker.nextNode(); slot; slot = walker.nextNode()) {
      if (!slot.data.startsWith('i18n:')) continue
      const marker = slot
      let label
      bind(
        marker.parentElement,
        marker.data.slice(5),
        () => {
          if (!marker.isConnected || (label && label.parentNode !== marker.parentNode))
            return undefined
          return label?.textContent ?? ''
        },
        (value) => {
          const next = labelNode(value)
          if (label) label.replaceWith(next)
          else marker.after(next)
          label = next
        }
      )
    }
    for (const name of attributes) {
      const attribute = 'data-i18n-' + name
      for (const element of document.querySelectorAll('[' + attribute + ']')) {
        bind(
          element,
          element.getAttribute(attribute),
          () => element.getAttribute(name),
          (value) => element.setAttribute(name, value)
        )
      }
    }
  }

  const sessionTitle = (session) =>
    session.titleNumber == null
      ? session.title
      : translate('tasks.numberedAlignment', session.titleNumber)
  const api = {
    getLanguage,
    joinLabels,
    labelNode,
    languages,
    refreshStatic,
    sessionTitle,
    setLanguage,
    setText,
    translate,
    translateMessage,
    installPacks,
  }
  if (typeof module === 'object') module.exports = api
  else {
    globalThis.liaLocale = api
    populateLanguages()
    bindStaticLabels()
    setLanguage(new URLSearchParams(location.search).get('language'))
    new MutationObserver(() => {
      originalSelectWidths()
      scheduleLabelFit(true)
    }).observe(document.body, {
      subtree: true,
      attributes: true,
      attributeFilter: ['hidden', 'open'],
    })
    window.addEventListener('resize', () => {
      originalSelectWidths()
      scheduleLabelFit(true)
    })
  }
})()
