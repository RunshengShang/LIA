const { parentPort, workerData } = require('node:worker_threads')
const { analyze } = require('./fasta-tools.cjs')

const controller = new AbortController()
parentPort.once('message', () => controller.abort())
analyze(workerData.file, workerData.bed, controller.signal)
  .then(
    (value) => parentPort.postMessage({ value }),
    (error) => parentPort.postMessage({ error: error.message, name: error.name })
  )
  .finally(() => parentPort.close())
