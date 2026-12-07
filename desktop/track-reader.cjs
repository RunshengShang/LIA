const path = require('node:path')
const { Worker } = require('node:worker_threads')

// Dedicated read worker: never serializes index builds with interactive viewport reads.
class TrackReader {
  #worker
  #script
  #jobs = new Map()
  #next = 0

  constructor(script = 'track-worker.cjs') {
    this.#script = script
  }

  request(action, source, region) {
    if (!this.#worker) {
      const worker = new Worker(path.join(__dirname, this.#script), {
        workerData: { reader: true },
      })
      this.#worker = worker
      worker.on('message', ({ id, value, error }) => {
        const job = this.#jobs.get(id)
        if (!job) return
        this.#jobs.delete(id)
        if (!this.#jobs.size) worker.unref()
        if (error !== undefined) job.reject(new Error(error))
        else job.resolve(value)
      })
      const fail = (error) => {
        if (this.#worker !== worker) return
        this.#worker = undefined
        for (const job of this.#jobs.values()) job.reject(error)
        this.#jobs.clear()
        worker.terminate().catch(() => {})
      }
      worker.on('error', fail)
      worker.on('exit', (code) => fail(new Error('轨道读取失败 · ' + code)))
    }
    const id = ++this.#next
    const worker = this.#worker
    return new Promise((resolve, reject) => {
      this.#jobs.set(id, { resolve, reject })
      worker.ref()
      try {
        worker.postMessage({
          id,
          action,
          db: source.db,
          annotation: Boolean(source.annotation),
          region,
        })
      } catch (error) {
        this.#jobs.delete(id)
        if (!this.#jobs.size) worker.unref()
        reject(error)
      }
    })
  }

  async close() {
    await this.#worker?.terminate()
  }
}

module.exports = { TrackReader }
