import { defineConfig } from 'vitest/config';

export default defineConfig({
  base: './',
  build: {
    target: 'es2022',
    chunkSizeWarningLimit: 6000,
    rollupOptions: {
      output: {
        manualChunks: (id: string) => (id.includes('node_modules/cesium') || id.includes('node_modules/@cesium') ? 'cesium' : undefined),
      },
    },
  },
  worker: { format: 'es' },
  // The globe imports Cesium lazily; pre-bundle it so the dev server does not re-optimise mid-session.
  optimizeDeps: { include: ['cesium'] },
  test: {
    include: ['tests/**/*.test.ts'],
    environment: 'node',
  },
});
