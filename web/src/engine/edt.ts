/**
 * Kesin Öklid uzaklık dönüşümü (Felzenszwalb–Huttenlocher, ayrılabilir, O(N)).
 * Kare ölçüleri tamsayı olarak (float64'te tam) hesaplanır; √ sonra alınır — SciPy'nin
 * `distance_transform_edt(sampling=1)` çıktısıyla bit düzeyinde aynıdır.
 */

const INF = 1e20;

function dt1d(f: Float64Array, n: number, d: Float64Array, v: Int32Array, z: Float64Array): void {
  let k = 0;
  v[0] = 0;
  z[0] = -INF;
  z[1] = INF;
  for (let q = 1; q < n; q++) {
    let s = (f[q] + q * q - (f[v[k]] + v[k] * v[k])) / (2 * q - 2 * v[k]);
    while (s <= z[k]) {
      k--;
      s = (f[q] + q * q - (f[v[k]] + v[k] * v[k])) / (2 * q - 2 * v[k]);
    }
    k++;
    v[k] = q;
    z[k] = s;
    z[k + 1] = INF;
  }
  k = 0;
  for (let q = 0; q < n; q++) {
    while (z[k + 1] < q) k++;
    const dq = q - v[k];
    d[q] = dq * dq + f[v[k]];
  }
}

/** `target[i] !== 0` olan en yakın piksele kare uzaklık (piksel birimi). Hedef yoksa ~1e20. */
export function edtSquared(target: Uint8Array, w: number, h: number): Float64Array {
  const out = new Float64Array(w * h);
  const n = Math.max(w, h);
  const f = new Float64Array(n);
  const d = new Float64Array(n);
  const v = new Int32Array(n);
  const z = new Float64Array(n + 1);
  for (let i = 0; i < w * h; i++) out[i] = target[i] ? 0 : INF;
  // sütunlar
  for (let x = 0; x < w; x++) {
    for (let y = 0; y < h; y++) f[y] = out[y * w + x];
    dt1d(f, h, d, v, z);
    for (let y = 0; y < h; y++) out[y * w + x] = d[y];
  }
  // satırlar
  for (let y = 0; y < h; y++) {
    for (let x = 0; x < w; x++) f[x] = out[y * w + x];
    dt1d(f, w, d, v, z);
    for (let x = 0; x < w; x++) out[y * w + x] = d[x];
  }
  return out;
}

/** Ω piksellerinden Ω dışına (1 piksel dış dolgu ile) EDT − ½: d(p) ≈ dist(p, Ω^c). */
export function distanceToOutside(mask: Uint8Array, w: number, h: number): Float64Array {
  const W = w + 2;
  const H = h + 2;
  const outside = new Uint8Array(W * H).fill(1);
  for (let y = 0; y < h; y++)
    for (let x = 0; x < w; x++) if (mask[y * w + x]) outside[(y + 1) * W + (x + 1)] = 0;
  const sq = edtSquared(outside, W, H);
  const out = new Float64Array(w * h);
  for (let y = 0; y < h; y++)
    for (let x = 0; x < w; x++) out[y * w + x] = Math.sqrt(sq[(y + 1) * W + (x + 1)]) - 0.5;
  return out;
}

/** Her pikselden kümeye (set[i] ≠ 0) Öklid uzaklık − ½ (yarım piksel düzeltmesi). */
export function distanceToSet(set: Uint8Array, w: number, h: number): Float64Array {
  const sq = edtSquared(set, w, h);
  const out = new Float64Array(w * h);
  for (let i = 0; i < w * h; i++) out[i] = Math.sqrt(sq[i]) - 0.5;
  return out;
}
