/** The CLI owns byte transport only. The same compiled MoonBit entry runs in the offline lab. */
import { createReadStream } from 'node:fs';
import { analyze } from '../_build/js/release/build/api/api.js';
import process from 'node:process';

async function readInput(path) {
  const input = path ? createReadStream(path) : process.stdin;
  const parts = [];
  let size = 0;
  for await (const part of input) {
    size += part.length;
    if (size > 16 * 1024 * 1024) throw Error('Input exceeds 16 MiB');
    parts.push(part);
  }
  return new TextDecoder('utf-8', {fatal: true}).decode(Buffer.concat(parts, size));
}

try {
  if (process.argv.length > 3) throw Error('Usage: node tools/run.mjs [request.json]');
  const request = await readInput(process.argv[2]);
  const answer = JSON.parse(analyze(request));
  if (!answer.ok) throw Error(answer.error);
  console.log(JSON.stringify(answer.result));
} catch (err) {
  console.error(err.message);
  process.exitCode = 1;
}
