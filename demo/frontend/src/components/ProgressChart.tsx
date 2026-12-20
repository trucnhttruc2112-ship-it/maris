import React, { useMemo } from 'react';
import { TelemetryEvent } from '../types';

interface Props {
  history: TelemetryEvent[];
  nUpper: number;
}

export const ProgressChart: React.FC<Props> = ({ history, nUpper }) => {
  const points = useMemo(
    () => history.filter((e) => typeof e.elapsed_sec === 'number' && typeof e.utilization === 'number'),
    [history]
  );

  if (points.length === 0) {
    return (
      <div className="h-28 flex items-center justify-center text-xs text-slate-500 border border-dashed border-borderSub rounded">
        Chưa có dữ liệu tiến trình thực
      </div>
    );
  }

  const W = 280;
  const H = 110;
  const padL = 32;
  const padR = 10;
  const padT = 10;
  const padB = 22;
  const maxT = Math.max(1, ...points.map((p) => p.elapsed_sec ?? 0));
  const peakU = Math.max(0, ...points.map((p) => p.utilization ?? 0));
  const maxU = Math.max(0.5, Math.min(1, peakU + 0.1));

  const sx = (t: number) => padL + (t / maxT) * (W - padL - padR);
  const sy = (u: number) => padT + (1 - Math.min(1, u) / maxU) * (H - padT - padB);

  const linePath = points
    .map((p, i) => `${i === 0 ? 'M' : 'L'} ${sx(p.elapsed_sec!).toFixed(1)} ${sy(p.utilization!).toFixed(1)}`)
    .join(' ');
  const areaPath =
    `${linePath} L ${sx(points[points.length - 1].elapsed_sec!).toFixed(1)} ${(H - padB).toFixed(1)} ` +
    `L ${sx(points[0].elapsed_sec!).toFixed(1)} ${(H - padB).toFixed(1)} Z`;

  const last = points[points.length - 1];

  return (
    <div className="bg-[#0a0f14] border border-borderSub rounded p-2">
      <div className="flex items-center justify-between text-[10px] text-slate-400 mb-1">
        <span>Hiệu suất theo thời gian</span>
        <span className="font-mono text-cyan-400">
          n={last.best_n ?? 0}/{nUpper}
        </span>
      </div>
      <svg viewBox={`0 0 ${W} ${H}`} className="w-full h-24">
        {[0, 0.5, 1].map((frac) => {
          const val = frac * maxU;
          const y = sy(val);
          return (
            <g key={frac}>
              <line x1={padL} y1={y} x2={W - padR} y2={y} stroke="#1c2733" strokeDasharray="3 3" />
              <text x={padL - 4} y={y + 3} textAnchor="end" fontSize="8" fill="#64748b">
                {Math.round(val * 100)}%
              </text>
            </g>
          );
        })}
        <path d={areaPath} fill="rgba(34,211,238,0.12)" />
        <path d={linePath} fill="none" stroke="#22d3ee" strokeWidth="1.8" />
        {points
          .filter((p) => p.event === 'improvement')
          .map((p, i) => (
            <circle key={i} cx={sx(p.elapsed_sec!)} cy={sy(p.utilization!)} r={2.5} fill="#34d399" />
          ))}
        <text x={padL} y={H - 5} fontSize="8" fill="#64748b">
          0s
        </text>
        <text x={W - padR} y={H - 5} textAnchor="end" fontSize="8" fill="#64748b">
          {maxT.toFixed(1)}s
        </text>
      </svg>
    </div>
  );
};
