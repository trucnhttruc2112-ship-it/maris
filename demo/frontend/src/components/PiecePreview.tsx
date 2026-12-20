import React from 'react';
import { PieceDef } from '../types';
import { colorForIndex } from '../utils/geometry';

interface Props {
  piece: PieceDef;
  index: number;
  size?: number;
}

export const PiecePreview: React.FC<Props> = ({ piece, index, size = 40 }) => {
  const color = colorForIndex(index);
  if (typeof piece.radius === 'number') {
    return (
      <svg width={size} height={size} viewBox="0 0 40 40" className="shrink-0">
        <circle
          cx={20}
          cy={20}
          r={15}
          fill={color + '33'}
          stroke={color}
          strokeWidth={1.6}
        />
      </svg>
    );
  }
  const verts = piece.vertices ?? [];
  if (verts.length < 3) return null;
  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
  for (const [x, y] of verts) {
    if (x < minX) minX = x;
    if (y < minY) minY = y;
    if (x > maxX) maxX = x;
    if (y > maxY) maxY = y;
  }
  const w = Math.max(1e-6, maxX - minX);
  const h = Math.max(1e-6, maxY - minY);
  const pad = 4;
  const scale = (size - 2 * pad) / Math.max(w, h);
  const ox = (size - w * scale) / 2;
  const oy = (size - h * scale) / 2;
  const pts = verts
    .map(([x, y]) => `${(ox + (x - minX) * scale).toFixed(1)},${(size - (oy + (y - minY) * scale)).toFixed(1)}`)
    .join(' ');
  return (
    <svg width={size} height={size} viewBox={`0 0 ${size} ${size}`} className="shrink-0">
      <polygon points={pts} fill={color + '33'} stroke={color} strokeWidth={1.4} strokeLinejoin="round" />
    </svg>
  );
};
