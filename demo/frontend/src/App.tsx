import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import {
  Activity,
  BarChart3,
  CheckCircle2,
  Copy,
  Download,
  Grid3X3,
  Layers,
  Play,
  Redo2,
  RotateCcw,
  ShieldCheck,
  Square,
  Undo2,
  Upload,
  AlertTriangle,
} from 'lucide-react';
import { FabricCanvas } from './components/FabricCanvas';
import { PiecePreview } from './components/PiecePreview';
import { ProgressChart } from './components/ProgressChart';
import { AnalyticsView } from './components/AnalyticsView';
import {
  BenchmarksResponse,
  InputInstance,
  OutputLayout,
  TelemetryEvent,
  ValidationResult,
} from './types';
import { pieceArea, rotatePlacementCCW, translatePlacement } from './utils/geometry';

const DEFAULT_INSTANCE: InputInstance = {
  L: 6000,
  W: 1500,
  pieces: [
    { id: 'R1', quantity: 2, vertices: [[0, 0], [60, 0], [60, 80], [0, 80]] },
    { id: 'C1', quantity: 1, radius: 50 },
  ],
};

function formatOfficialJson(layout: OutputLayout): string {
  const cleaned = {
    placements: layout.placements.map((p) => {
      if (p.center) {
        return {
          set_id: p.set_id,
          piece_id: p.piece_id,
          center: [Number(p.center[0].toFixed(9)), Number(p.center[1].toFixed(9))],
        };
      }
      return {
        set_id: p.set_id,
        piece_id: p.piece_id,
        vertices: (p.vertices ?? []).map(([x, y]) => [Number(x.toFixed(9)), Number(y.toFixed(9))]),
      };
    }),
  };
  return JSON.stringify(cleaned, null, 2);
}

export default function App() {
  const [tab, setTab] = useState<'workspace' | 'analytics'>('workspace');
  const [samples, setSamples] = useState<Record<string, string[]>>({});
  const [sampleGroup, setSampleGroup] = useState<'dev' | 'synthetic' | 'holdout'>('dev');
  const [sampleName, setSampleName] = useState<string>('');
  const [importName, setImportName] = useState('');
  const [instance, setInstance] = useState<InputInstance>(DEFAULT_INSTANCE);
  const [layout, setLayout] = useState<OutputLayout>({ placements: [] });
  const [undoStack, setUndoStack] = useState<OutputLayout[]>([]);
  const [redoStack, setRedoStack] = useState<OutputLayout[]>([]);
  const [validation, setValidation] = useState<ValidationResult | null>(null);

  const [mode, setMode] = useState<'fast' | 'balanced' | 'competition' | 'custom'>('fast');
  const [customTime, setCustomTime] = useState<number>(10);
  const [clearance, setClearance] = useState<number>(1.0001);
  const [seed, setSeed] = useState<number>(42);

  const [solving, setSolving] = useState(false);
  const [jobId, setJobId] = useState<string | null>(null);
  const [telemetry, setTelemetry] = useState<TelemetryEvent[]>([]);
  const [activeStrategy, setActiveStrategy] = useState<string>('—');
  const [runtimeSec, setRuntimeSec] = useState<number>(0);

  const [colorMode, setColorMode] = useState<'set' | 'type'>('set');
  const [showGrid, setShowGrid] = useState(true);
  const [selectedIdx, setSelectedIdx] = useState<number | null>(null);
  const [benchmarks, setBenchmarks] = useState<BenchmarksResponse | null>(null);
  const [copied, setCopied] = useState(false);
  const [statusMsg, setStatusMsg] = useState<string>('Đang kiểm tra kết nối backend...');
  const [backendOnline, setBackendOnline] = useState<boolean>(false);
  const [solverReady, setSolverReady] = useState<boolean>(false);

  const fileInputRef = useRef<HTMLInputElement>(null);
  const abortRef = useRef<AbortController | null>(null);
  const stopTimerRef = useRef<number | null>(null);
  const dragSnapshotRef = useRef<OutputLayout | null>(null);
  const loadedInitialRef = useRef<boolean>(false);

  const setArea = useMemo(
    () => instance.pieces.reduce((sum, p) => sum + pieceArea(p) * p.quantity, 0),
    [instance]
  );
  const nUpper = useMemo(
    () => (setArea > 0 ? Math.floor((instance.L * instance.W) / setArea) : 0),
    [instance.L, instance.W, setArea]
  );

  const loadSample = useCallback(async (group: 'dev' | 'synthetic' | 'holdout', name: string) => {
    try {
      const r = await fetch(`/api/samples/${group}/${encodeURIComponent(name)}`);
      if (!r.ok) return;
      const data: InputInstance = await r.json();
      setInstance({ L: data.L ?? 6000, W: data.W ?? 1500, pieces: data.pieces });
      setImportName('');
      setLayout({ placements: [] });
      setUndoStack([]);
      setRedoStack([]);
      setValidation(null);
      setTelemetry([]);
      setSelectedIdx(null);
      setActiveStrategy('—');
      setRuntimeSec(0);
      setStatusMsg(`Đã nạp mẫu: ${name}`);
    } catch {
      setStatusMsg(`Lỗi khi nạp mẫu ${name}`);
    }
  }, []);

  const refreshBackendData = useCallback(async () => {
    try {
      const [samplesRes, benchRes] = await Promise.all([
        fetch('/api/samples'),
        fetch('/api/benchmarks'),
      ]);
      if (samplesRes.ok) {
        const data: Record<string, string[]> = await samplesRes.json();
        setSamples(data);
        if (!loadedInitialRef.current) {
          const firstDev = data.dev?.[0] ?? data.synthetic?.[0];
          if (firstDev) {
            const grp = data.dev?.includes(firstDev) ? 'dev' : 'synthetic';
            setSampleGroup(grp);
            setSampleName(firstDev);
            loadedInitialRef.current = true;
            await loadSample(grp, firstDev);
          }
        }
      }
      if (benchRes.ok) {
        const b: BenchmarksResponse = await benchRes.json();
        setBenchmarks(b);
      }
    } catch {
      // handled by health check
    }
  }, [loadSample]);

  const checkHealth = useCallback(async () => {
    try {
      const r = await fetch('/api/health', { cache: 'no-store' });
      if (!r.ok) throw new Error('bad status');
      const h = await r.json();
      const online = h.status === 'ok';
      setBackendOnline(online);
      setSolverReady(Boolean(h.solver_ready));
      if (online && !loadedInitialRef.current) {
        await refreshBackendData();
      }
    } catch {
      setBackendOnline(false);
      setSolverReady(false);
      setStatusMsg('Chưa kết nối backend FastAPI (chạy port 8000)');
    }
  }, [refreshBackendData]);

  useEffect(() => {
    checkHealth();
    const timer = window.setInterval(checkHealth, 5000);
    return () => window.clearInterval(timer);
  }, [checkHealth]);

  const runValidate = useCallback(
    async (targetLayout?: OutputLayout) => {
      const toCheck = targetLayout ?? layout;
      try {
        const r = await fetch('/api/validate', {
          method: 'POST',
          headers: { 'Content-Type': 'application/json' },
          body: JSON.stringify({ input_data: instance, output_data: toCheck }),
        });
        if (!r.ok) {
          const error = await r.json().catch(() => ({}));
          setStatusMsg(typeof error.detail === 'string' ? error.detail : `Không thể kiểm tra (HTTP ${r.status})`);
          return;
        }
        const vr: ValidationResult = await r.json();
        setValidation(vr);
        setStatusMsg(vr.valid ? `Hợp lệ: ${vr.num_sets}/${vr.n_upper} bộ` : `Vi phạm: ${vr.violations.length} lỗi`);
      } catch {
        setStatusMsg('Không thể kiểm tra (backend chưa sẵn sàng)');
      }
    },
    [instance, layout]
  );

  const runOptimize = useCallback(async () => {
    if (solving) return;
    setSolving(true);
    setTelemetry([]);
    setActiveStrategy('initializing');
    setStatusMsg('Đang tối ưu bằng engine C++20...');
    const ctrl = new AbortController();
    abortRef.current = ctrl;

    try {
      const resp = await fetch('/api/solve/stream', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        signal: ctrl.signal,
        body: JSON.stringify({
          input_data: instance,
          mode,
          time_limit_sec: mode === 'custom' ? customTime : undefined,
          clearance,
          seed,
        }),
      });
      if (!resp.ok || !resp.body) {
        const error = await resp.json().catch(() => ({}));
        throw new Error(typeof error.detail === 'string' ? error.detail : `HTTP ${resp.status}`);
      }

      const reader = resp.body.getReader();
      const decoder = new TextDecoder();
      let buf = '';

      while (true) {
        const { done, value } = await reader.read();
        if (done) break;
        buf += decoder.decode(value, { stream: true });
        const parts = buf.split('\n\n');
        buf = parts.pop() ?? '';
        for (const chunk of parts) {
          const line = chunk.trim();
          if (!line.startsWith('data:')) continue;
          const payload = line.slice(5).trim();
          try {
            const ev: TelemetryEvent = JSON.parse(payload);
            if (ev.event === 'job' && ev.job_id) {
              setJobId(ev.job_id);
              if (ev.profile) setActiveStrategy(ev.profile);
            } else if (ev.event === 'error') {
              setStatusMsg(ev.message || 'Solver gặp lỗi.');
            } else if (ev.event === 'start' || ev.event === 'progress' || ev.event === 'improvement' || ev.event === 'done') {
              setTelemetry((prev) => [...prev, ev]);
              if (ev.strategy) setActiveStrategy(ev.strategy);
              if (typeof ev.elapsed_sec === 'number') setRuntimeSec(ev.elapsed_sec);
            } else if (ev.event === 'final') {
              if (ev.output) {
                setUndoStack((s) => [...s.slice(-20), layout]);
                setRedoStack([]);
                setLayout(ev.output);
              }
              if (ev.validation) {
                setValidation(ev.validation);
                const prefix = ev.stopped ? 'Đã dừng — giữ' : 'Hoàn tất:';
                setStatusMsg(
                  ev.validation.valid
                    ? `${prefix} ${ev.validation.num_sets}/${ev.validation.n_upper} bộ (${(ev.validation.utilization * 100).toFixed(2)}%)`
                    : `Không hợp lệ (${ev.validation.violations.length} lỗi)`
                );
              }
            }
          } catch {
            // ignore malformed event chunk
          }
        }
      }
    } catch (error) {
      setStatusMsg(ctrl.signal.aborted ? 'Đã dừng tối ưu' : (error instanceof Error ? error.message : 'Không thể tối ưu'));
    } finally {
      if (stopTimerRef.current !== null) {
        window.clearTimeout(stopTimerRef.current);
        stopTimerRef.current = null;
      }
      setSolving(false);
      setJobId(null);
      abortRef.current = null;
    }
  }, [solving, instance, mode, customTime, clearance, seed, layout]);

  const stopOptimize = useCallback(async () => {
    setStatusMsg('Đang dừng an toàn và lưu nghiệm tốt nhất...');
    if (jobId) {
      // Wait for cooperative solver exit and the backend's `final` SSE event carrying
      // the best atomically checkpointed incumbent. Do NOT abort the stream immediately!
      await fetch(`/api/solve/${jobId}/stop`, { method: 'POST' }).catch(() => {});
      if (stopTimerRef.current !== null) {
        window.clearTimeout(stopTimerRef.current);
      }
      const ctrl = abortRef.current;
      stopTimerRef.current = window.setTimeout(() => {
        ctrl?.abort();
      }, 5000);
    } else {
      abortRef.current?.abort();
      setSolving(false);
    }
  }, [jobId]);

  const handleImportFile = (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = () => {
      try {
        const data = JSON.parse(String(reader.result));
        if (Array.isArray(data.pieces)) {
          setImportName(file.name.replace(/\.json$/i, ''));
          setInstance({ L: data.L ?? 6000, W: data.W ?? 1500, pieces: data.pieces });
          setLayout({ placements: [] });
          setUndoStack([]);
          setRedoStack([]);
          setValidation(null);
          setTelemetry([]);
          setStatusMsg(`Đã nhập đề: ${file.name}`);
        } else if (Array.isArray(data.placements)) {
          setUndoStack((s) => [...s.slice(-20), layout]);
          setLayout({ placements: data.placements });
          runValidate({ placements: data.placements });
        }
      } catch {
        setStatusMsg('File JSON không hợp lệ');
      }
    };
    reader.readAsText(file);
    e.target.value = '';
  };

  const handleExport = () => {
    const jsonStr = formatOfficialJson(layout);
    const blob = new Blob([jsonStr], { type: 'application/json' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `nestra_${importName || sampleName || 'solution'}_placements.json`;
    a.click();
    URL.revokeObjectURL(url);
  };

  const handleCopyJson = () => {
    navigator.clipboard.writeText(formatOfficialJson(layout));
    setCopied(true);
    setTimeout(() => setCopied(false), 1500);
  };

  const handleMovePiece = useCallback((idx: number, dx: number, dy: number, commit: boolean) => {
    if (commit) {
      if (dragSnapshotRef.current) {
        setUndoStack((s) => [...s.slice(-30), dragSnapshotRef.current!]);
        setRedoStack([]);
        dragSnapshotRef.current = null;
      }
      return;
    }
    setLayout((prev) => {
      if (!dragSnapshotRef.current) dragSnapshotRef.current = prev;
      const next = prev.placements.map((p, i) => (i === idx ? translatePlacement(p, dx, dy) : p));
      return { placements: next };
    });
  }, []);

  const handleRotatePiece = useCallback((idx: number, deg: number) => {
    setLayout((prev) => {
      setUndoStack((s) => [...s.slice(-30), prev]);
      setRedoStack([]);
      const next = prev.placements.map((p, i) => (i === idx ? rotatePlacementCCW(p, deg) : p));
      return { placements: next };
    });
  }, []);

  const handleUndo = () => {
    if (undoStack.length === 0) return;
    const prev = undoStack[undoStack.length - 1];
    setUndoStack((s) => s.slice(0, -1));
    setRedoStack((s) => [...s, layout]);
    setLayout(prev);
  };

  const handleRedo = () => {
    if (redoStack.length === 0) return;
    const next = redoStack[redoStack.length - 1];
    setRedoStack((s) => s.slice(0, -1));
    setUndoStack((s) => [...s, layout]);
    setLayout(next);
  };

  const lastTel = telemetry[telemetry.length - 1];
  const displayN = validation?.num_sets ?? lastTel?.best_n ?? 0;
  const displayUtil = validation?.utilization ?? lastTel?.utilization ?? 0;
  const displayWa = validation?.waste_area ?? lastTel?.best_wa ?? instance.L * instance.W;

  const jsonPreview = useMemo(() => {
    if (layout.placements.length === 0) return '{\n  "placements": []\n}';
    const full = formatOfficialJson(layout);
    return full.length > 6000 ? full.slice(0, 6000) + '\n... (đã rút gọn xem trước; nhấn Tải JSON để xuất đầy đủ)' : full;
  }, [layout]);

  return (
    <div className="h-screen flex flex-col bg-[#090d12] text-slate-100 select-none">
      {/* Top Toolbar */}
      <header className="h-12 shrink-0 bg-panel border-b border-borderSub px-3 flex items-center justify-between gap-2">
        <div className="flex items-center gap-3">
          <div className="flex items-center gap-2">
            <div className="w-7 h-7 rounded bg-gradient-to-br from-cyan-400 to-emerald-400 flex items-center justify-center text-slate-950 font-black text-xs">
              N
            </div>
            <div>
              <div className="text-sm font-bold tracking-tight leading-none">
                NESTRA <span className="text-cyan-400">AI</span>
              </div>
              <div className="text-[9px] text-slate-500 uppercase tracking-widest leading-none mt-0.5">
                IT Hackathon 2026
              </div>
            </div>
          </div>

          <div className="h-6 w-px bg-borderSub mx-1" />

          <div className="flex bg-[#090d12] border border-borderSub rounded p-0.5">
            <button
              onClick={() => setTab('workspace')}
              className={`px-2.5 py-1 text-xs rounded flex items-center gap-1.5 ${
                tab === 'workspace' ? 'bg-cyan-500/20 text-cyan-300' : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              <Layers className="w-3.5 h-3.5" /> Không gian xếp
            </button>
            <button
              onClick={() => {
                setTab('analytics');
                fetch('/api/benchmarks')
                  .then((r) => r.json())
                  .then((b: BenchmarksResponse) => setBenchmarks(b))
                  .catch(() => {});
              }}
              className={`px-2.5 py-1 text-xs rounded flex items-center gap-1.5 ${
                tab === 'analytics' ? 'bg-cyan-500/20 text-cyan-300' : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              <BarChart3 className="w-3.5 h-3.5" /> Benchmark
            </button>
          </div>
        </div>

        {/* Center Actions */}
        <div className="flex items-center gap-1.5">
          <input ref={fileInputRef} type="file" accept=".json" className="hidden" onChange={handleImportFile} />
          <button
            onClick={() => fileInputRef.current?.click()}
            className="px-2.5 py-1.5 text-xs rounded border border-borderSub hover:bg-panelAlt flex items-center gap-1.5"
          >
            <Upload className="w-3.5 h-3.5 text-slate-300" /> Nhập JSON
          </button>

          {!solving ? (
            <button
              onClick={runOptimize}
              className="px-3 py-1.5 text-xs font-semibold rounded bg-cyan-500 hover:bg-cyan-400 text-slate-950 flex items-center gap-1.5"
            >
              <Play className="w-3.5 h-3.5 fill-current" /> Tối ưu
            </button>
          ) : (
            <button
              onClick={stopOptimize}
              className="px-3 py-1.5 text-xs font-semibold rounded bg-rose-500 hover:bg-rose-400 text-white flex items-center gap-1.5"
            >
              <Square className="w-3 h-3 fill-current" /> Dừng &amp; Giữ
            </button>
          )}

          <button
            onClick={() => runValidate()}
            className="px-2.5 py-1.5 text-xs rounded border border-borderSub hover:bg-panelAlt flex items-center gap-1.5"
          >
            <ShieldCheck className="w-3.5 h-3.5 text-emerald-400" /> Kiểm tra
          </button>

          <button
            onClick={handleExport}
            disabled={layout.placements.length === 0}
            className="px-2.5 py-1.5 text-xs rounded border border-borderSub hover:bg-panelAlt disabled:opacity-40 flex items-center gap-1.5"
          >
            <Download className="w-3.5 h-3.5 text-cyan-400" /> Xuất JSON
          </button>

          <div className="h-5 w-px bg-borderSub mx-0.5" />

          <button onClick={handleUndo} disabled={undoStack.length === 0} title="Hoàn tác" className="p-1.5 rounded hover:bg-panelAlt disabled:opacity-30">
            <Undo2 className="w-3.5 h-3.5" />
          </button>
          <button onClick={handleRedo} disabled={redoStack.length === 0} title="Làm lại" className="p-1.5 rounded hover:bg-panelAlt disabled:opacity-30">
            <Redo2 className="w-3.5 h-3.5" />
          </button>
          <button
            onClick={() => {
              setUndoStack((s) => [...s.slice(-20), layout]);
              setLayout({ placements: [] });
              setValidation(null);
              setSelectedIdx(null);
            }}
            title="Đặt lại mặt vải"
            className="p-1.5 rounded hover:bg-panelAlt"
          >
            <RotateCcw className="w-3.5 h-3.5" />
          </button>
          <button
            onClick={() => setShowGrid((g) => !g)}
            title="Bật/tắt lưới"
            className={`p-1.5 rounded ${showGrid ? 'bg-cyan-500/20 text-cyan-300' : 'hover:bg-panelAlt text-slate-400'}`}
          >
            <Grid3X3 className="w-3.5 h-3.5" />
          </button>
          <button
            onClick={() => setColorMode((m) => (m === 'set' ? 'type' : 'set'))}
            className="px-2 py-1 text-[11px] rounded border border-borderSub hover:bg-panelAlt text-slate-300"
          >
            Màu: {colorMode === 'set' ? 'Theo Bộ' : 'Theo Loại'}
          </button>
        </div>

        <div className="flex items-center gap-1.5 shrink-0">
          <button
            onClick={() => { checkHealth(); refreshBackendData(); }}
            title={backendOnline ? 'Backend FastAPI đang kết nối (nhấn để kiểm tra lại)' : 'Backend offline — nhấn để thử kết nối lại'}
            className={`px-2 py-0.5 text-[10px] font-mono rounded-full border flex items-center gap-1 ${
              backendOnline
                ? 'bg-emerald-500/15 border-emerald-500/40 text-emerald-300'
                : 'bg-rose-500/15 border-rose-500/40 text-rose-300'
            }`}
          >
            <span className={`w-1.5 h-1.5 rounded-full ${backendOnline ? 'bg-emerald-400' : 'bg-rose-400'}`} />
            {backendOnline ? 'API Online' : 'API Offline'}
          </button>
          <span
            title={solverReady ? 'C++20 nestra_solver.exe sẵn sàng' : 'Chưa tìm thấy nestra_solver.exe'}
            className={`px-2 py-0.5 text-[10px] font-mono rounded-full border flex items-center gap-1 ${
              solverReady
                ? 'bg-cyan-500/15 border-cyan-500/40 text-cyan-300'
                : 'bg-amber-500/15 border-amber-500/40 text-amber-300'
            }`}
          >
            <span className={`w-1.5 h-1.5 rounded-full ${solverReady ? 'bg-cyan-400' : 'bg-amber-400'}`} />
            {solverReady ? 'C++20 Ready' : 'No Solver'}
          </span>
          <div className="text-[11px] font-mono text-slate-400 truncate max-w-[170px]" title={statusMsg}>
            {statusMsg}
          </div>
        </div>
      </header>

      {tab === 'analytics' ? (
        <AnalyticsView data={benchmarks} />
      ) : (
        <div className="flex-1 flex min-h-0">
          {/* Left Panel */}
          <aside className="w-64 shrink-0 bg-panel border-r border-borderSub flex flex-col min-h-0">
            <div className="p-3 border-b border-borderSub space-y-2">
              <div className="text-[10px] uppercase tracking-wider text-slate-400 font-semibold">
                Bộ dữ liệu mẫu
              </div>
              <div className="grid grid-cols-3 gap-1">
                {(['dev', 'synthetic', 'holdout'] as const).map((g) => (
                  <button
                    key={g}
                    onClick={() => {
                      setSampleGroup(g);
                      const first = samples[g]?.[0];
                      if (first) {
                        setSampleName(first);
                        loadSample(g, first);
                      }
                    }}
                    className={`py-1 text-[10px] rounded border uppercase font-medium ${
                      sampleGroup === g
                        ? 'bg-cyan-500/20 border-cyan-500/50 text-cyan-300'
                        : 'border-borderSub text-slate-400 hover:text-slate-200'
                    }`}
                  >
                    {g}
                  </button>
                ))}
              </div>
              <select
                value={sampleName}
                onChange={(e) => {
                  setSampleName(e.target.value);
                  loadSample(sampleGroup, e.target.value);
                }}
                className="w-full bg-[#090d12] border border-borderSub rounded px-2 py-1.5 text-xs font-mono text-slate-200 focus:outline-none focus:border-cyan-500"
              >
                {(samples[sampleGroup] ?? []).map((name) => (
                  <option key={name} value={name}>
                    {name}
                  </option>
                ))}
              </select>
            </div>

            {/* Solver settings */}
            <div className="p-3 border-b border-borderSub space-y-2">
              <div className="text-[10px] uppercase tracking-wider text-slate-400 font-semibold">
                Cấu hình Solver
              </div>
              <div className="grid grid-cols-2 gap-1">
                {(['fast', 'balanced', 'competition', 'custom'] as const).map((m) => (
                  <button
                    key={m}
                    onClick={() => setMode(m)}
                    className={`py-1 text-[10px] rounded border uppercase font-medium ${
                      mode === m
                        ? 'bg-emerald-500/20 border-emerald-500/50 text-emerald-300'
                        : 'border-borderSub text-slate-400 hover:text-slate-200'
                    }`}
                  >
                    {m}
                  </button>
                ))}
              </div>
              {mode === 'custom' && (
                <div className="flex items-center justify-between text-xs">
                  <span className="text-slate-400">Giới hạn (s)</span>
                  <input
                    type="number"
                    min={0.5}
                    max={118}
                    step={0.5}
                    value={customTime}
                    onChange={(e) => setCustomTime(Number(e.target.value))}
                    className="w-20 bg-[#090d12] border border-borderSub rounded px-1.5 py-0.5 font-mono text-right"
                  />
                </div>
              )}
              <div className="flex items-center justify-between text-xs">
                <span className="text-slate-400">Khe nội bộ (mm)</span>
                <input
                  type="number"
                  step={0.0001}
                  min={1.0}
                  value={clearance}
                  onChange={(e) => setClearance(Number(e.target.value))}
                  className="w-20 bg-[#090d12] border border-borderSub rounded px-1.5 py-0.5 font-mono text-right"
                />
              </div>
              <div className="flex items-center justify-between text-xs">
                <span className="text-slate-400">Seed</span>
                <input
                  type="number"
                  value={seed}
                  onChange={(e) => setSeed(Number(e.target.value))}
                  className="w-20 bg-[#090d12] border border-borderSub rounded px-1.5 py-0.5 font-mono text-right"
                />
              </div>
            </div>

            {/* Piece inventory */}
            <div className="flex-1 overflow-auto p-3 space-y-1.5">
              <div className="flex items-center justify-between text-[10px] uppercase tracking-wider text-slate-400 font-semibold mb-1">
                <span>Danh sách mảnh ({instance.pieces.length} loại)</span>
                <span className="font-mono text-slate-500">
                  {instance.pieces.reduce((s, p) => s + p.quantity, 0)}/bộ
                </span>
              </div>
              {instance.pieces.map((p, idx) => (
                <div
                  key={p.id}
                  className="flex items-center gap-2 p-1.5 rounded bg-[#0a0f15] border border-borderSub/60 hover:border-cyan-500/40"
                >
                  <PiecePreview piece={p} index={idx} size={34} />
                  <div className="min-w-0 flex-1">
                    <div className="flex items-center justify-between">
                      <span className="text-xs font-mono font-semibold text-slate-200 truncate">{p.id}</span>
                      <span className="text-[10px] font-mono bg-slate-800 text-cyan-300 px-1.5 rounded">
                        ×{p.quantity}
                      </span>
                    </div>
                    <div className="text-[10px] text-slate-500 font-mono">
                      {typeof p.radius === 'number'
                        ? `Tròn r=${p.radius}`
                        : `${p.vertices?.length ?? 0} đỉnh`} · {Math.round(pieceArea(p)).toLocaleString('en-US')} mm²
                    </div>
                  </div>
                </div>
              ))}
            </div>
          </aside>

          {/* Center Canvas */}
          <FabricCanvas
            instance={instance}
            placements={layout.placements}
            violations={validation?.violations ?? []}
            colorMode={colorMode}
            selectedIdx={selectedIdx}
            onSelect={setSelectedIdx}
            onMove={handleMovePiece}
            onRotate={handleRotatePiece}
            showGrid={showGrid}
          />

          {/* Right Panel */}
          <aside className="w-80 shrink-0 bg-panel border-l border-borderSub flex flex-col min-h-0 overflow-auto p-3 space-y-3">
            {/* Validity Status */}
            <div
              className={`rounded-lg p-2.5 border flex items-center gap-2 ${
                validation === null
                  ? 'bg-panelAlt border-borderSub text-slate-300'
                  : validation.valid
                  ? 'bg-emerald-500/10 border-emerald-500/40 text-emerald-300'
                  : 'bg-rose-500/10 border-rose-500/40 text-rose-300'
              }`}
            >
              {validation === null ? (
                <Activity className="w-4 h-4 text-slate-400 shrink-0" />
              ) : validation.valid ? (
                <CheckCircle2 className="w-4 h-4 text-emerald-400 shrink-0" />
              ) : (
                <AlertTriangle className="w-4 h-4 text-rose-400 shrink-0" />
              )}
              <div className="text-xs font-semibold">
                {validation === null
                  ? 'Chưa kiểm tra'
                  : validation.valid
                  ? 'HỢP LỆ — ĐẠT CHUẨN HÌNH HỌC'
                  : `KHÔNG HỢP LỆ (${validation.violations.length} vi phạm)`}
              </div>
            </div>

            {/* KPI Cards */}
            <div className="grid grid-cols-2 gap-2">
              <div className="bg-[#0a0f15] border border-borderSub rounded p-2.5">
                <div className="text-[10px] uppercase text-slate-500">Số bộ hoàn chỉnh (n)</div>
                <div className="text-xl font-mono font-bold text-cyan-300 leading-tight mt-0.5">
                  {displayN} <span className="text-xs font-normal text-slate-500">/ {nUpper}</span>
                </div>
              </div>
              <div className="bg-[#0a0f15] border border-borderSub rounded p-2.5">
                <div className="text-[10px] uppercase text-slate-500">Hiệu suất sử dụng</div>
                <div className="text-xl font-mono font-bold text-emerald-300 leading-tight mt-0.5">
                  {(displayUtil * 100).toFixed(2)}%
                </div>
              </div>
              <div className="bg-[#0a0f15] border border-borderSub rounded p-2.5">
                <div className="text-[10px] uppercase text-slate-500">Vải thừa (WA)</div>
                <div className="text-sm font-mono font-semibold text-slate-100 mt-0.5">
                  {Math.round(displayWa).toLocaleString('en-US')} <span className="text-[10px] text-slate-500">mm²</span>
                </div>
              </div>
              <div className="bg-[#0a0f15] border border-borderSub rounded p-2.5">
                <div className="text-[10px] uppercase text-slate-500">Thời gian chạy</div>
                <div className="text-sm font-mono font-semibold text-slate-100 mt-0.5">
                  {runtimeSec.toFixed(2)}s
                </div>
              </div>
            </div>

            <div className="text-[11px] bg-[#0a0f15] border border-borderSub rounded px-2.5 py-1.5 flex items-center justify-between">
              <span className="text-slate-400">Chiến lược hiện tại</span>
              <span className="font-mono text-cyan-300 truncate max-w-[155px]">{activeStrategy}</span>
            </div>

            {/* Live Progress Chart */}
            <ProgressChart history={telemetry} nUpper={nUpper} />

            {/* Violations List */}
            {validation && validation.violations.length > 0 && (
              <div className="bg-rose-950/30 border border-rose-500/30 rounded p-2 space-y-1">
                <div className="text-[10px] uppercase font-semibold text-rose-300">Chi tiết vi phạm (tối đa 5)</div>
                {validation.violations.slice(0, 5).map((v, i) => (
                  <div key={i} className="text-[10px] font-mono text-rose-200 leading-snug">
                    • [{v.code}] {v.message}
                  </div>
                ))}
              </div>
            )}

            {/* Official JSON preview */}
            <div className="flex-1 flex flex-col min-h-[160px] bg-[#0a0f15] border border-borderSub rounded overflow-hidden">
              <div className="px-2.5 py-1.5 border-b border-borderSub flex items-center justify-between">
                <span className="text-[10px] uppercase text-slate-400 font-semibold">JSON đầu ra chính thức</span>
                <button
                  onClick={handleCopyJson}
                  className="text-[10px] flex items-center gap-1 text-cyan-400 hover:text-cyan-300"
                >
                  <Copy className="w-3 h-3" /> {copied ? 'Đã chép' : 'Sao chép'}
                </button>
              </div>
              <pre className="flex-1 overflow-auto p-2 text-[10px] font-mono text-slate-300 select-text whitespace-pre-wrap break-all">
                {jsonPreview}
              </pre>
            </div>
          </aside>
        </div>
      )}
    </div>
  );
}
