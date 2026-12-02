import fs from "node:fs";
import fsp from "node:fs/promises";
import path from "node:path";

const manifestPaths = process.argv.slice(2);
if (!manifestPaths.length) {
  throw new Error("用法: node parallel_downloader.mjs <manifest.json> [...]");
}

const manifests = await Promise.all(
  manifestPaths.map(async (manifestPath) =>
    JSON.parse(await fsp.readFile(manifestPath, "utf8")),
  ),
);
const root = manifests[0].root;
const seenJobs = new Set();
const jobs = manifests
  .flatMap((manifest) => manifest.jobs)
  .filter((job) => {
    const key = `${job.url}\t${job.group}\t${job.name}`;
    if (seenJobs.has(key)) return false;
    seenJobs.add(key);
    return true;
  });
const chunkSize = 2 * 1024 * 1024;
const maxActiveJobs = Number(process.env.MAX_ACTIVE_JOBS || 4);
const connectionOverride = Number(process.env.GEO_CONNECTIONS || 0);
const downloadTimeout = Number(process.env.DOWNLOAD_TIMEOUT_MS || 240000);
const logPath = path.join(root, "..", "logs", "download_progress.jsonl");
await fsp.mkdir(path.dirname(logPath), { recursive: true });

async function log(event) {
  await fsp.appendFile(logPath, JSON.stringify({ at: new Date().toISOString(), ...event }) + "\n");
}

async function head(job) {
  let last;
  for (let attempt = 0; attempt < 10; attempt += 1) {
    try {
      const response = await fetch(job.url, {
        method: "HEAD",
        headers: { "User-Agent": "Mozilla/5.0 research-downloader" },
        signal: AbortSignal.timeout(60000),
      });
      if (response.ok) return Number(response.headers.get("content-length"));
      last = new Error(`HEAD HTTP ${response.status}`);
    } catch (error) {
      last = error;
    }
    await new Promise((resolve) => setTimeout(resolve, 1000 * (attempt + 1)));
  }
  throw last;
}

async function fetchChunk(job, start, end) {
  let last;
  for (let attempt = 0; attempt < 30; attempt += 1) {
    try {
      const response = await fetch(job.url, {
        headers: {
          Range: `bytes=${start}-${end}`,
          "User-Agent": "Mozilla/5.0 research-downloader",
        },
        signal: AbortSignal.timeout(downloadTimeout),
      });
      if (response.status === 206 || response.status === 200) {
        const bytes = Buffer.from(await response.arrayBuffer());
        const expected = end - start + 1;
        if (response.status === 200 && expected !== job.size) {
          throw new Error("服务器未执行分段请求");
        }
        if (bytes.length !== expected) {
          throw new Error(`分片长度 ${bytes.length}/${expected}`);
        }
        return bytes;
      }
      last = new Error(`分片 HTTP ${response.status}`);
    } catch (error) {
      last = error;
    }
    await new Promise((resolve) => setTimeout(resolve, Math.min(15000, 1200 * (attempt + 1))));
  }
  throw last;
}

async function download(job) {
  const directory = path.join(root, job.group);
  const destination = path.join(directory, job.name);
  await fsp.mkdir(directory, { recursive: true });

  if (!job.size) job.size = await head(job);
  if (await fsp.stat(destination).then((item) => item.size === job.size).catch(() => false)) {
    await log({ event: "already_complete", name: job.name, size: job.size });
    return;
  }

  const partsDirectory = path.join(directory, `.${job.name}.parts`);
  await fsp.mkdir(partsDirectory, { recursive: true });
  const ranges = [];
  for (let start = 0; start < job.size; start += chunkSize) {
    ranges.push([start, Math.min(job.size - 1, start + chunkSize - 1)]);
  }

  let next = 0;
  let completed = 0;
  const started = Date.now();
  await log({ event: "start", name: job.name, size: job.size, chunks: ranges.length });

  async function worker() {
    while (true) {
      const index = next++;
      if (index >= ranges.length) return;
      const partPath = path.join(partsDirectory, `${String(index).padStart(5, "0")}.part`);
      const [start, end] = ranges[index];
      const expected = end - start + 1;
      const existing = await fsp.stat(partPath).then((item) => item.size).catch(() => -1);
      if (existing !== expected) {
        const bytes = await fetchChunk(job, start, end);
        const temporary = `${partPath}.tmp`;
        await fsp.writeFile(temporary, bytes);
        await fsp.rename(temporary, partPath);
      }
      completed += 1;
      if (completed % 10 === 0 || completed === ranges.length) {
        await log({
          event: "progress",
          name: job.name,
          completed_chunks: completed,
          total_chunks: ranges.length,
          completed_bytes: ranges.slice(0, next).reduce((sum, range) => sum + range[1] - range[0] + 1, 0),
          total_bytes: job.size,
        });
      }
    }
  }

  await Promise.all(
    Array.from(
      {
        length: Math.min(
          connectionOverride || job.connections || 2,
          ranges.length,
        ),
      },
      () => worker(),
    ),
  );

  const temporaryDestination = `${destination}.combining`;
  const output = fs.createWriteStream(temporaryDestination);
  for (let index = 0; index < ranges.length; index += 1) {
    const partPath = path.join(partsDirectory, `${String(index).padStart(5, "0")}.part`);
    const bytes = await fsp.readFile(partPath);
    if (!output.write(bytes)) await new Promise((resolve) => output.once("drain", resolve));
  }
  await new Promise((resolve, reject) => output.end((error) => (error ? reject(error) : resolve())));
  const combinedSize = (await fsp.stat(temporaryDestination)).size;
  if (combinedSize !== job.size) throw new Error(`合并大小错误 ${combinedSize}/${job.size}`);
  await fsp.rename(temporaryDestination, destination);
  await fsp.rm(partsDirectory, { recursive: true, force: true });
  await log({
    event: "complete",
    name: job.name,
    size: job.size,
    seconds: (Date.now() - started) / 1000,
  });
}

const queue = [...jobs];
const active = new Set();
const failures = [];

while (queue.length || active.size) {
  while (active.size < maxActiveJobs && queue.length) {
    const job = queue.shift();
    const promise = download(job)
      .catch(async (error) => {
        failures.push({ name: job.name, error: error.message });
        await log({ event: "failed", name: job.name, error: error.message });
      })
      .finally(() => active.delete(promise));
    active.add(promise);
  }
  if (active.size) await Promise.race(active);
}

await log({ event: "finished", failures });
if (failures.length) {
  console.error(JSON.stringify(failures, null, 2));
  process.exitCode = 1;
}
