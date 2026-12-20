import { PieceDef, PlacementItem } from '../types';

export function pieceArea(p: PieceDef): number {
  if (typeof p.radius === 'number') {
    return Math.PI * p.radius * p.radius;
  }
  const v = p.vertices ?? [];
  let s = 0;
  for (let i = 0; i < v.length; i++) {
    const [x1, y1] = v[i];
    const [x2, y2] = v[(i + 1) % v.length];
    s += x1 * y2 - x2 * y1;
  }
  return 0.5 * Math.abs(s);
}

export function polygonCentroid(verts: [number, number][]): [number, number] {
  if (!verts.length) return [0, 0];
  let a2 = 0, cx = 0, cy = 0;
  for (let i = 0; i < verts.length; i++) {
    const [x1, y1] = verts[i];
    const [x2, y2] = verts[(i + 1) % verts.length];
    const c = x1 * y2 - x2 * y1;
    a2 += c;
    cx += (x1 + x2) * c;
    cy += (y1 + y2) * c;
  }
  if (Math.abs(a2) < 1e-12) {
    return [
      verts.reduce((a, b) => a + b[0], 0) / verts.length,
      verts.reduce((a, b) => a + b[1], 0) / verts.length,
    ];
  }
  return [cx / (3 * a2), cy / (3 * a2)];
}

export function rotatePlacementCCW(item: PlacementItem, angleDeg: number): PlacementItem {
  if (item.center || !item.vertices) return item;
  const rad = (angleDeg * Math.PI) / 180;
  const c = Math.cos(rad);
  const s = Math.sin(rad);
  const [gx, gy] = polygonCentroid(item.vertices);
  const verts: [number, number][] = item.vertices.map(([x, y]) => {
    const dx = x - gx;
    const dy = y - gy;
    return [gx + dx * c - dy * s, gy + dx * s + dy * c];
  });
  return { ...item, vertices: verts };
}

export function translatePlacement(item: PlacementItem, dx: number, dy: number): PlacementItem {
  if (item.center) {
    return { ...item, center: [item.center[0] + dx, item.center[1] + dy] };
  }
  if (item.vertices) {
    return { ...item, vertices: item.vertices.map(([x, y]) => [x + dx, y + dy]) };
  }
  return item;
}

export function pointInPlacement(
  px: number,
  py: number,
  item: PlacementItem,
  pieceMap: Map<string, PieceDef>
): boolean {
  if (item.center) {
    const r = pieceMap.get(item.piece_id)?.radius ?? 10;
    return Math.hypot(px - item.center[0], py - item.center[1]) <= r;
  }
  const verts = item.vertices;
  if (!verts || verts.length < 3) return false;
  let inside = false;
  for (let i = 0, j = verts.length - 1; i < verts.length; j = i++) {
    const [xi, yi] = verts[i];
    const [xj, yj] = verts[j];
    const intersect = yi > py !== yj > py && px < ((xj - xi) * (py - yi)) / (yj - yi) + xi;
    if (intersect) inside = !inside;
  }
  return inside;
}

const PALETTE = [
  '#22d3ee', '#34d399', '#f59e0b', '#a78bfa', '#fb7185',
  '#38bdf8', '#4ade80', '#fbbf24', '#c084fc', '#f472b6',
  '#2dd4bf', '#a3e635', '#fb923c', '#818cf8', '#e879f9',
  '#60a5fa', '#86efac', '#fcd34d', '#93c5fd', '#fda4af',
];

export function colorForIndex(idx: number): string {
  return PALETTE[((idx % PALETTE.length) + PALETTE.length) % PALETTE.length];
}
