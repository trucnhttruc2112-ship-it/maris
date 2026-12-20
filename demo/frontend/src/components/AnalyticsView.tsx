import React, { useMemo, useState } from 'react';
import { BenchmarksResponse } from '../types';

interface Props {
  data: BenchmarksResponse | null;
}

export const AnalyticsView: React.FC<Props> = ({ data }) => {
  const [selectedSplit, setSelectedSplit] = useState<'dev' | 'synthetic' | 'holdout'>('dev');

  const filtered = useMemo(() => {
    if (!data) return [];
    return data.summaries
      .filter((s) => s.split === selectedSplit)
      .sort((a, b) => a.mean_utilization - b.mean_utilization);
  }, [data, selectedSplit]);

  if (!data || data.summaries.length === 0) {
    return (
      <div className="flex-1 flex items-center justify-center text-slate-400 text-sm">
        Chưa có dữ liệu benchmark trong thư mục <code className="mx-1 text-cyan-400">results/</code>.
      </div>
    );
  }

  return (
    <div className="flex-1 overflow-auto p-6 bg-[#090d12]">
      <div className="max-w-6xl mx-auto space-y-6">
        <div className="flex items-center justify-between">
          <div>
            <h2 className="text-lg font-semibold text-slate-100">Phân tích Benchmark thực tế</h2>
            <p className="text-xs text-slate-400">
              Dữ liệu trực tiếp từ <code>results/*_summary.json</code> — đối chiếu chéo C++ exact &amp; Python Shapely validator
            </p>
          </div>
          <div className="flex gap-1 bg-panel border border-borderSub rounded p-1">
            {(['dev', 'synthetic', 'holdout'] as const).map((sp) => (
              <button
                key={sp}
                onClick={() => setSelectedSplit(sp)}
                className={`px-3 py-1 text-xs rounded font-medium transition ${
                  selectedSplit === sp ? 'bg-cyan-500/20 text-cyan-300 border border-cyan-500/40' : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                {sp.toUpperCase()}
              </button>
            ))}
          </div>
        </div>

        {filtered.length === 0 ? (
          <div className="p-8 text-center text-slate-500 border border-borderSub rounded bg-panel">
            Chưa có kết quả cho tập <b>{selectedSplit}</b>.
          </div>
        ) : (
          <>
            {/* Bar chart of mean utilization */}
            <div className="bg-panel border border-borderSub rounded-lg p-4">
              <h3 className="text-xs uppercase tracking-wider text-slate-400 mb-4">
                Tỷ lệ sử dụng vải trung bình ({selectedSplit})
              </h3>
              <div className="space-y-3">
                {filtered.map((s) => {
                  const pct = s.mean_utilization * 100;
                  return (
                    <div key={`${s.tag}_${s.split}`} className="flex items-center gap-3">
                      <div className="w-28 text-xs font-mono text-slate-200 shrink-0">{s.tag}</div>
                      <div className="flex-1 h-6 bg-[#0a0f15] rounded overflow-hidden border border-borderSub/60">
                        <div
                          className="h-full bg-gradient-to-r from-cyan-600 to-emerald-400 flex items-center justify-end pr-2 text-[11px] font-mono font-semibold text-slate-950 transition-all"
                          style={{ width: `${Math.max(4, pct)}%` }}
                        >
                          {pct.toFixed(2)}%
                        </div>
                      </div>
                      <div className="w-28 text-right text-xs font-mono text-slate-300 shrink-0">
                        {s.total_sets}/{s.total_upper} bộ
                      </div>
                    </div>
                  );
                })}
              </div>
            </div>

            {/* Detailed Summary Table */}
            <div className="bg-panel border border-borderSub rounded-lg overflow-hidden">
              <table className="w-full text-xs text-left">
                <thead className="bg-panelAlt text-slate-400 uppercase tracking-wider text-[10px]">
                  <tr>
                    <th className="px-4 py-3">Phiên bản</th>
                    <th className="px-4 py-3">Chế độ</th>
                    <th className="px-4 py-3 text-right">Số bộ test</th>
                    <th className="px-4 py-3 text-right">Hợp lệ</th>
                    <th className="px-4 py-3 text-right">Timeout</th>
                    <th className="px-4 py-3 text-right">Tổng số bộ (n)</th>
                    <th className="px-4 py-3 text-right">Sử dụng TB</th>
                    <th className="px-4 py-3 text-right">Tổng WA (mm²)</th>
                    <th className="px-4 py-3 text-right">TG TB (s)</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-borderSub/60 font-mono">
                  {filtered.map((s) => (
                    <tr key={`${s.tag}_${s.split}`} className="hover:bg-panelAlt/60">
                      <td className="px-4 py-2.5 text-cyan-300 font-semibold">{s.tag}</td>
                      <td className="px-4 py-2.5 text-slate-300">{s.mode}{s.time_limit ? ` (${s.time_limit}s)` : ''}</td>
                      <td className="px-4 py-2.5 text-right">{s.count}</td>
                      <td className="px-4 py-2.5 text-right text-emerald-400">
                        {(s.validity_rate * 100).toFixed(0)}%
                      </td>
                      <td className="px-4 py-2.5 text-right">{s.timeout_count}</td>
                      <td className="px-4 py-2.5 text-right font-semibold">{s.total_sets}/{s.total_upper}</td>
                      <td className="px-4 py-2.5 text-right text-emerald-300">{(s.mean_utilization * 100).toFixed(2)}%</td>
                      <td className="px-4 py-2.5 text-right">{Math.round(s.total_waste_area).toLocaleString('en-US')}</td>
                      <td className="px-4 py-2.5 text-right">{s.mean_runtime_sec.toFixed(2)}s</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </>
        )}
      </div>
    </div>
  );
};
