# Cloudflare edition v0.2

Deploy to the existing Worker `mabrig-archaeorx`, not a new Worker. The configuration includes both custom domains shown in the dashboard. Verify there are no other routes or bindings on the existing Worker before deploying.

Git integration: Settings > Builds > Connect repository, select this repository and main branch. Root directory /, build command blank, deploy command `npx wrangler deploy`. Alternatively copy the complete worker.mjs source into the existing Worker's dashboard editor and deploy (no asset binding required).

Verify /api/health, /api/evidence, and the home page. The Cloudflare edition implements source-linked evidence and CSV chronology audit. GPA/PCA and spatial ML remain in the original Python application. No new archaeological discovery is claimed.

Local validation: six seed records, one dated fossil, five undated records; malformed age, invalid schema, duplicate IDs, and quoted CSV handling checked. Production deployment not yet verified.

## First connected build

The existing Worker is connected to the main branch. This documentation-only commit triggers the first build. Verify the build result and production health endpoint before claiming deployment success.
