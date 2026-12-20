import React, { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { Maximize2, Minimize2, Minus, Plus, RotateCw, Scan } from 'lucide-react';
import { InputInstance, PlacementItem, ViolationItem } from '../types';
import {
  colorForIndex,
  pointInPlacement,
  polygonCentroid,
} from '../utils/geometry';

interface Props {
  instance: InputInstance;
  placements: PlacementItem[];
  violations: ViolationItem[];
  colorMode: 'set' | 'type';
  selectedIdx: number | null;
  onSelect: (idx: number | null) => void;
  onMove: (idx: number, dx: number, dy: number, commit: boolean) => void;
  onRotate: (idx: number, deg: number) => void;
  showGrid: boolean;
}

export const FabricCanvas: React.FC<Props> = ({
  instance,
  placements,
  violations,
  colorMode,
  selectedIdx,
  onSelect,
  onMove,
  onRotate,
  showGrid,
}) => {
  const containerRef = useRef<HTMLDivElement>(null);
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const [size, setSize] = useState({ w: 900, h: 520 });
  const [zoom, setZoom] = useState(1);
  const [pan, setPan] = useState({ x: 0, y: 0 });
  const [hoverWorld, setHoverWorld] = useState<{ x: number; y: number } | null>(null);
  const [fullscreen, setFullscreen] = useState(false);

  const dragRef = useRef<{
    kind: 'pan' | 'piece';
    idx: number;
    startClientX: number;
    startClientY: number;
    lastWorldX: number;
    lastWorldY: number;
  } | null>(null);

  const pieceMap = useMemo(() => {
    const m = new Map<string, (typeof instance.pieces)[number]>();
    instance.pieces.forEach((p) => m.set(p.id, p));
    return m;
  }, [instance]);

  const typeIndexMap = useMemo(() => {
    const m = new Map<string, number>();
    instance.pieces.forEach((p, i) => m.set(p.id, i));
    return m;
  }, [instance]);

  const badIndices = useMemo(() => {
    const s = new Set<number>();
    violations.forEach((v) => {
      if (v.placement_a >= 0) s.add(v.placement_a);
      if (v.placement_b >= 0) s.add(v.placement_b);
    });
    return s;
  }, [violations]);

  // Fit fabric sheet nicely inside viewport with padding for rulers
  const baseScale = useMemo(() => {
    const padX = 72;
    const padY = 64;
    return Math.min((size.w - padX) / Math.max(1, instance.L), (size.h - padY) / Math.max(1, instance.W));
  }, [size, instance.L, instance.W]);

  const scale = baseScale * zoom;

  // Origin (0,0) is bottom-left; +X right, +Y up
  const worldToScreen = useCallback(
    (wx: number, wy: number) => {
      const sheetW = instance.L * scale;
      const sheetH = instance.W * scale;
      const ox = (size.w - sheetW) / 2 + pan.x + 14;
      const oy = (size.h + sheetH) / 2 + pan.y - 8;
      return { x: ox + wx * scale, y: oy - wy * scale };
    },
    [instance.L, instance.W, scale, size.w, size.h, pan.x, pan.y]
  );

  const screenToWorld = useCallback(
    (sx: number, sy: number) => {
      const sheetW = instance.L * scale;
      const sheetH = instance.W * scale;
      const ox = (size.w - sheetW) / 2 + pan.x + 14;
      const oy = (size.h + sheetH) / 2 + pan.y - 8;
      return { x: (sx - ox) / scale, y: (oy - sy) / scale };
    },
    [instance.L, instance.W, scale, size.w, size.h, pan.x, pan.y]
  );

  const fitView = useCallback(() => {
    setZoom(1);
    setPan({ x: 0, y: 0 });
  }, []);

  useEffect(() => {
    const el = containerRef.current;
    if (!el) return;
    const ro = new ResizeObserver((entries) => {
      const cr = entries[0].contentRect;
      setSize({ w: Math.max(200, cr.width), h: Math.max(200, cr.height) });
    });
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  // Draw crisp High-DPI Canvas 2D
  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(size.w * dpr);
    canvas.height = Math.round(size.h * dpr);
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = '#070b10';
    ctx.fillRect(0, 0, size.w, size.h);

    const p0 = worldToScreen(0, 0);
    const p1 = worldToScreen(instance.L, instance.W);
    const rectX = p0.x;
    const rectY = p1.y;
    const rectW = p1.x - p0.x;
    const rectH = p0.y - p1.y;

    // Sheet background
    ctx.fillStyle = '#0e1620';
    ctx.fillRect(rectX, rectY, rectW, rectH);

    // Millimeter Grid & Rulers
    const targetPx = 80;
    const rawStep = targetPx / Math.max(1e-6, scale);
    const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
    const gridStep =
      rawStep / mag <= 1 ? mag : rawStep / mag <= 2 ? 2 * mag : rawStep / mag <= 5 ? 5 * mag : 10 * mag;

    if (showGrid) {
      ctx.strokeStyle = '#182433';
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (let x = 0; x <= instance.L + 1e-6; x += gridStep) {
        const sx = worldToScreen(x, 0).x;
        ctx.moveTo(sx, rectY);
        ctx.lineTo(sx, rectY + rectH);
      }
      for (let y = 0; y <= instance.W + 1e-6; y += gridStep) {
        const sy = worldToScreen(0, y).y;
        ctx.moveTo(rectX, sy);
        ctx.lineTo(rectX + rectW, sy);
      }
      ctx.stroke();
    }

    // Ruler labels
    ctx.fillStyle = '#64748b';
    ctx.font = '10px JetBrains Mono, Consolas, monospace';
    ctx.textAlign = 'center';
    for (let x = 0; x <= instance.L + 1e-6; x += gridStep) {
      const sx = worldToScreen(x, 0).x;
      ctx.fillText(`${Math.round(x)}`, sx, rectY + rectH + 14);
    }
    ctx.textAlign = 'right';
    for (let y = 0; y <= instance.W + 1e-6; y += gridStep) {
      const sy = worldToScreen(0, y).y;
      ctx.fillText(`${Math.round(y)}`, rectX - 6, sy + 3);
    }

    // Fabric border
    ctx.strokeStyle = '#38bdf8';
    ctx.lineWidth = 1.5;
    ctx.strokeRect(rectX, rectY, rectW, rectH);

    // Draw placements
    for (let i = 0; i < placements.length; i++) {
      const pl = placements[i];
      const isBad = badIndices.has(i);
      const isSel = selectedIdx === i;
      const colorIdx = colorMode === 'set' ? pl.set_id - 1 : (typeIndexMap.get(pl.piece_id) ?? 0);
      const baseColor = isBad ? '#ef4444' : colorForIndex(colorIdx);

      ctx.fillStyle = isSel ? baseColor + '88' : isBad ? 'rgba(239,68,68,0.45)' : baseColor + '44';
      ctx.strokeStyle = isSel ? '#ffffff' : baseColor;
      ctx.lineWidth = isSel ? 2.2 : isBad ? 2.0 : 1.0;

      if (pl.center) {
        const r = pieceMap.get(pl.piece_id)?.radius ?? 10;
        const c = worldToScreen(pl.center[0], pl.center[1]);
        ctx.beginPath();
        ctx.arc(c.x, c.y, Math.max(1, r * scale), 0, Math.PI * 2);
        ctx.fill();
        ctx.stroke();
      } else if (pl.vertices && pl.vertices.length >= 3) {
        ctx.beginPath();
        const first = worldToScreen(pl.vertices[0][0], pl.vertices[0][1]);
        ctx.moveTo(first.x, first.y);
        for (let k = 1; k < pl.vertices.length; k++) {
          const pt = worldToScreen(pl.vertices[k][0], pl.vertices[k][1]);
          ctx.lineTo(pt.x, pt.y);
        }
        ctx.closePath();
        ctx.fill();
        ctx.stroke();
      }

      // Piece label when zoomed in or selected
      if (isSel || (scale > 0.28 && placements.length <= 220)) {
        const [gx, gy] = pl.center ? pl.center : polygonCentroid(pl.vertices ?? []);
        const sp = worldToScreen(gx, gy);
        ctx.fillStyle = isSel ? '#ffffff' : '#cbd5e1';
        ctx.font = isSel ? 'bold 11px JetBrains Mono, monospace' : '9px JetBrains Mono, monospace';
        ctx.textAlign = 'center';
        ctx.fillText(`${pl.piece_id}#${pl.set_id}`, sp.x, sp.y + 3);
      }
    }

    // Origin axis indicator at (0,0)
    ctx.fillStyle = '#22d3ee';
    ctx.beginPath();
    ctx.arc(p0.x, p0.y, 3.5, 0, Math.PI * 2);
    ctx.fill();
  }, [size, scale, instance, placements, badIndices, selectedIdx, colorMode, showGrid, worldToScreen, pieceMap, typeIndexMap]);

  // Mouse handlers
  const handleMouseDown = (e: React.MouseEvent<HTMLCanvasElement>) => {
    const rect = canvasRef.current!.getBoundingClientRect();
    const sx = e.clientX - rect.left;
    const sy = e.clientY - rect.top;
    const w = screenToWorld(sx, sy);

    let hit = -1;
    for (let i = placements.length - 1; i >= 0; i--) {
      if (pointInPlacement(w.x, w.y, placements[i], pieceMap)) {
        hit = i;
        break;
      }
    }
    if (hit >= 0 && e.button === 0) {
      onSelect(hit);
      dragRef.current = {
        kind: 'piece',
        idx: hit,
        startClientX: e.clientX,
        startClientY: e.clientY,
        lastWorldX: w.x,
        lastWorldY: w.y,
      };
    } else {
      onSelect(null);
      dragRef.current = {
        kind: 'pan',
        idx: -1,
        startClientX: e.clientX,
        startClientY: e.clientY,
        lastWorldX: pan.x,
        lastWorldY: pan.y,
      };
    }
  };

  const handleMouseMove = (e: React.MouseEvent<HTMLCanvasElement>) => {
    const rect = canvasRef.current!.getBoundingClientRect();
    const sx = e.clientX - rect.left;
    const sy = e.clientY - rect.top;
    const w = screenToWorld(sx, sy);
    setHoverWorld(w);

    const d = dragRef.current;
    if (!d) return;
    if (d.kind === 'pan') {
      setPan({
        x: d.lastWorldX + (e.clientX - d.startClientX),
        y: d.lastWorldY + (e.clientY - d.startClientY),
      });
    } else if (d.kind === 'piece') {
      const dx = w.x - d.lastWorldX;
      const dy = w.y - d.lastWorldY;
      d.lastWorldX = w.x;
      d.lastWorldY = w.y;
      onMove(d.idx, dx, dy, false);
    }
  };

  const handleMouseUp = () => {
    const d = dragRef.current;
    if (d && d.kind === 'piece') {
      onMove(d.idx, 0, 0, true);
    }
    dragRef.current = null;
  };

  const handleWheel = (e: React.WheelEvent<HTMLCanvasElement>) => {
    e.preventDefault();
    const factor = e.deltaY < 0 ? 1.15 : 0.87;
    setZoom((z) => Math.max(0.4, Math.min(20, z * factor)));
  };

  // Keyboard shortcut: R rotates selected piece +15° CCW
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (selectedIdx === null) return;
      if (e.target instanceof HTMLInputElement || e.target instanceof HTMLTextAreaElement) return;
      if (e.key === 'r' || e.key === 'R') {
        e.preventDefault();
        onRotate(selectedIdx, e.shiftKey ? -15 : 15);
      }
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [selectedIdx, onRotate]);

  return (
    <div
      ref={containerRef}
      className={`${
        fullscreen ? 'fixed inset-0 z-50' : 'relative flex-1 min-w-0 min-h-0'
      } bg-[#070b10] flex flex-col`}
    >
      <canvas
        ref={canvasRef}
        className="w-full h-full cursor-crosshair select-none"
        onMouseDown={handleMouseDown}
        onMouseMove={handleMouseMove}
        onMouseUp={handleMouseUp}
        onMouseLeave={handleMouseUp}
        onWheel={handleWheel}
      />

      {/* Floating bottom-left coordinates & fabric readout */}
      <div className="pointer-events-none absolute top-3 left-3 flex items-center gap-2 text-[11px] font-mono bg-[#0b1118]/90 border border-borderSub rounded px-2.5 py-1 text-slate-300">
        <span className="text-cyan-400">
          {instance.L} × {instance.W} mm
        </span>
        <span className="text-slate-600">|</span>
        <span>
          {hoverWorld ? `X:${hoverWorld.x.toFixed(1)} Y:${hoverWorld.y.toFixed(1)}` : 'Gốc (0,0) dưới-trái'}
        </span>
        {selectedIdx !== null && placements[selectedIdx] && (
          <>
            <span className="text-slate-600">|</span>
            <span className="text-emerald-400">
              Chọn: {placements[selectedIdx].piece_id} (Bộ {placements[selectedIdx].set_id})
            </span>
          </>
        )}
      </div>

      {/* Floating view controls */}
      <div className="absolute bottom-3 right-3 flex items-center gap-1 bg-[#0b1118]/90 border border-borderSub rounded p-1">
        {selectedIdx !== null && (
          <button
            onClick={() => onRotate(selectedIdx, 15)}
            title="Xoay +15° ngược chiều kim đồng hồ (R)"
            className="px-2 py-1 text-xs rounded hover:bg-slate-800 text-emerald-400 flex items-center gap-1"
          >
            <RotateCw className="w-3.5 h-3.5" /> +15°
          </button>
        )}
        <button
          onClick={() => setZoom((z) => Math.max(0.4, z * 0.8))}
          title="Thu nhỏ"
          className="p-1.5 rounded hover:bg-slate-800 text-slate-300"
        >
          <Minus className="w-3.5 h-3.5" />
        </button>
        <span className="text-[11px] font-mono w-11 text-center text-slate-400">
          {Math.round(zoom * 100)}%
        </span>
        <button
          onClick={() => setZoom((z) => Math.min(20, z * 1.25))}
          title="Phóng to"
          className="p-1.5 rounded hover:bg-slate-800 text-slate-300"
        >
          <Plus className="w-3.5 h-3.5" />
        </button>
        <button
          onClick={fitView}
          title="Vừa màn hình"
          className="p-1.5 rounded hover:bg-slate-800 text-slate-300"
        >
          <Scan className="w-3.5 h-3.5" />
        </button>
        <button
          onClick={() => setFullscreen((f) => !f)}
          title="Toàn màn hình"
          className="p-1.5 rounded hover:bg-slate-800 text-slate-300"
        >
          {fullscreen ? <Minimize2 className="w-3.5 h-3.5" /> : <Maximize2 className="w-3.5 h-3.5" />}
        </button>
      </div>
    </div>
  );
};
