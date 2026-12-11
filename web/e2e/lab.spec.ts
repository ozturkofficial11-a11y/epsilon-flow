import { expect, type Page, test } from "@playwright/test";

async function metric(page: Page, scope: string, name: string): Promise<string> {
  return page.locator(`[data-testid=${scope}] dt`, { hasText: name }).first().locator("xpath=following-sibling::dd[1]").innerText();
}

test("2B: şablon ve ε kaydırıcısı canlı metrikleri günceller", async ({ page }) => {
  await page.goto("/");
  await expect(page.getByRole("heading", { name: "ε-akışı laboratuvarı" })).toBeVisible();
  expect(Number(await metric(page, "metrics", "μ(Ω)"))).toBeGreaterThan(4);
  const before = await metric(page, "metrics", "mutlak hata");
  await page.getByTestId("eps").fill("-0.7");
  await expect.poll(() => metric(page, "metrics", "mutlak hata")).not.toBe(before);
  // Dikdörtgen: hata ≈ (4 − π)ε² (ε/h büyükken)
  const eps = Number((await metric(page, "metrics", "ε")).split(" ")[0]);
  const err = Number(await metric(page, "metrics", "mutlak hata"));
  expect(Math.abs(err / ((4 - Math.PI) * eps * eps) - 1)).toBeLessThan(0.1);
});

test("2B: Canvas'a fareyle L-şekli çizilir ve çekirdek eklenir", async ({ page }) => {
  await page.goto("/");
  await page.getByTestId("template").selectOption("custom");
  const canvas = page.getByTestId("canvas");
  const box = (await canvas.boundingBox())!;
  const at = (fx: number, fy: number): [number, number] => [box.x + fx * box.width, box.y + fy * box.height];
  for (const [fx, fy] of [[0.1, 0.1], [0.9, 0.1], [0.9, 0.45], [0.45, 0.45], [0.45, 0.9]] as const) {
    await page.mouse.click(...at(fx, fy));
  }
  await page.mouse.dblclick(...at(0.1, 0.9));
  expect(Number(await metric(page, "metrics", "μ(Ω)"))).toBeGreaterThan(3);
  await page.mouse.click(...at(0.25, 0.3));
  await expect.poll(() => metric(page, "metrics", "ulaşılan bileşen")).toBe("1 / 1");
  const estimate = await metric(page, "metrics", "Önerme 8′ tahmini");
  expect(estimate).not.toContain("çokgen değil");
  // Canvas gerçekten çizilmiş olmalı (Ω ve A renkleri)
  const distinct = await canvas.evaluate((c: HTMLCanvasElement) => {
    const d = c.getContext("2d")!.getImageData(0, 0, c.width, c.height).data;
    const set = new Set<number>();
    for (let i = 0; i < d.length; i += 4 * 97) set.add((d[i] << 16) | (d[i + 1] << 8) | d[i + 2]);
    return set.size;
  });
  expect(distinct).toBeGreaterThan(3);
});

test("2B: dar boğazda zincir animasyonu ilerler", async ({ page }) => {
  await page.goto("/");
  await page.getByTestId("template").selectOption("neck");
  await page.getByTestId("eps").fill(String(Math.log10(0.155)));
  await expect.poll(() => metric(page, "metrics", "ε-sıçraması")).toBe("1");
  await page.getByTestId("play").click();
  await expect.poll(async () => {
    const s = await metric(page, "metrics", "zincir adımı").catch(() => "C0 / C0");
    return Number(s.match(/^C(\d+)/)?.[1] ?? 0);
  }, { timeout: 10_000 }).toBeGreaterThan(3);
});

test("3B: sekme WebGL ile çizer, ε kaydırıcısı vadi boğazında atlamayı gösterir", async ({ page }) => {
  await page.goto("/");
  await page.getByTestId("tab-3d").click();
  const canvas = page.getByTestId("canvas3d");
  await expect(canvas).toBeVisible({ timeout: 20_000 });
  await expect.poll(() => metric(page, "metrics3d", "Ω₋ε bileşeni"), { timeout: 20_000 }).toBe("1");
  await page.getByTestId("surface").selectOption("hills");
  await page.getByTestId("eps3d").fill("0.355");
  await expect.poll(() => metric(page, "metrics3d", "ulaşılan bileşen"), { timeout: 20_000 }).toBe("2 / 2");
  expect(await metric(page, "metrics3d", "ε-sıçraması")).toBe("1");
  await page.getByTestId("cut").fill("0.5");
  // WebGL tamponu boş olmamalı: arka plan dışı piksel sayısı
  await page.waitForTimeout(500);
  const nonBg = await canvas.evaluate((c: HTMLCanvasElement) => {
    const tmp = document.createElement("canvas");
    tmp.width = c.width;
    tmp.height = c.height;
    const ctx = tmp.getContext("2d")!;
    ctx.drawImage(c, 0, 0);
    const d = ctx.getImageData(0, 0, c.width, c.height).data;
    let n = 0;
    for (let i = 0; i < d.length; i += 4 * 13) if (Math.abs(d[i] - 25) + Math.abs(d[i + 1] - 25) + Math.abs(d[i + 2] - 25) > 30) n++;
    return n;
  });
  expect(nonBg).toBeGreaterThan(500);
});
