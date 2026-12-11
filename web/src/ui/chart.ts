/** Küçük log-log yakınsama grafiği (Canvas 2D). */

export interface Series {
  label: string;
  color: string;
  dash?: number[];
  points: [number, number][];
}

export interface ChartTheme {
  text: string;
  muted: string;
  grid: string;
  surface: string;
}

export function drawLogLog(
  ctx: CanvasRenderingContext2D,
  width: number,
  height: number,
  series: Series[],
  marker: [number, number] | null,
  theme: ChartTheme,
): void {
  ctx.clearRect(0, 0, width, height);
  const pts = series.flatMap((s) => s.points).filter(([x, y]) => x > 0 && y > 0);
  if (pts.length < 2) {
    ctx.fillStyle = theme.muted;
    ctx.font = "12px system-ui";
    ctx.fillText("veri yok", 12, height / 2);
    return;
  }
  const pad = { l: 44, r: 10, t: 10, b: 26 };
  const lx = pts.map(([x]) => Math.log10(x));
  const ly = pts.map(([, y]) => Math.log10(y));
  const x0 = Math.min(...lx);
  const x1 = Math.max(...lx);
  const y0 = Math.floor(Math.min(...ly));
  const y1 = Math.ceil(Math.max(...ly));
  const X = (v: number): number => pad.l + ((Math.log10(v) - x0) / (x1 - x0 || 1)) * (width - pad.l - pad.r);
  const Y = (v: number): number =>
    height - pad.b - ((Math.log10(v) - y0) / (y1 - y0 || 1)) * (height - pad.t - pad.b);

  ctx.strokeStyle = theme.grid;
  ctx.lineWidth = 1;
  ctx.fillStyle = theme.muted;
  ctx.font = "10px system-ui";
  for (let e = y0; e <= y1; e++) {
    const y = Y(10 ** e);
    ctx.beginPath();
    ctx.moveTo(pad.l, y);
    ctx.lineTo(width - pad.r, y);
    ctx.stroke();
    ctx.fillText(`1e${e}`, 4, y + 3);
  }
  ctx.fillText("ε →", width - pad.r - 22, height - 8);
  ctx.fillText(`${10 ** x0 < 0.01 ? (10 ** x0).toExponential(1) : (10 ** x0).toFixed(3)}`, pad.l, height - 8);

  for (const s of series) {
    const p = s.points.filter(([x, y]) => x > 0 && y > 0);
    if (p.length < 2) continue;
    ctx.strokeStyle = s.color;
    ctx.lineWidth = 2;
    ctx.setLineDash(s.dash ?? []);
    ctx.beginPath();
    p.forEach(([x, y], i) => (i ? ctx.lineTo(X(x), Y(y)) : ctx.moveTo(X(x), Y(y))));
    ctx.stroke();
  }
  ctx.setLineDash([]);
  if (marker && marker[0] > 0 && marker[1] > 0) {
    ctx.fillStyle = series[0]?.color ?? theme.text;
    ctx.strokeStyle = theme.surface;
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.arc(X(marker[0]), Y(marker[1]), 5, 0, 2 * Math.PI);
    ctx.fill();
    ctx.stroke();
  }
}
