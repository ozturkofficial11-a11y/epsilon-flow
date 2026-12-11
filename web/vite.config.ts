import { defineConfig } from "vitest/config";

export default defineConfig({
  base: "./",
  build: {
    // three.js (~600 kB) yalnızca 3B sekmesi açılınca dinamik olarak yüklenir; ayrı parça.
    chunkSizeWarningLimit: 800,
    rollupOptions: { output: { manualChunks: { three: ["three"] } } },
  },
  test: {
    globals: true,
    environment: "node",
    include: ["tests/**/*.test.ts"],
  },
});
