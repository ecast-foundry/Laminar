// Both languages say everything the page asks for.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { KEYS } from '../i18n.js';

const here = dirname(fileURLToPath(import.meta.url));

test('Spanish and English have the same keys', () => {
  assert.deepEqual([...KEYS.es].sort(), [...KEYS.en].sort());
});

test('every key used by the page and the app exists', () => {
  const html = readFileSync(join(here, '..', 'index.html'), 'utf8');
  const app = readFileSync(join(here, '..', 'app.js'), 'utf8');
  const used = new Set([
    ...[...html.matchAll(/data-i18n(?:-html|-title|-label)?="([^"]+)"/g)].map((m) => m[1]),
    ...[...app.matchAll(/\bt\('([A-Za-z0-9_]+)'/g)].map((m) => m[1]),
  ]);
  const missing = [...used].filter((k) => !KEYS.es.includes(k));
  assert.deepEqual(missing, []);
  assert.ok(used.size > 50);
});
