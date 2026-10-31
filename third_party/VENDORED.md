# Vendored third-party material

## K-Dense-AI/drug-discovery-agent-skills

- **Upstream repository:** https://github.com/K-Dense-AI/drug-discovery-agent-skills
- **Pinned commit:** `d5d44a381ceb348b62149bbdec2d3043b2b41092`
  (`chore: update security scan report [skip ci]`, committed 2026-10-26)
- **Retrieval date:** 2026-10-31
- **License:** MIT (`third_party/drug-discovery-agent-skills/LICENSE.md`,
  copyright (c) 2025 K-Dense Inc.)
- **Location:** `third_party/drug-discovery-agent-skills/` (full tree at the
  pinned commit, `.git/` excluded)

### Why it is vendored

The `add-chemistry-curation` build prompt directs installing this MIT-licensed
K-Dense "agent skills" repository for the rdkit/datamol/medchem skill layer.
Agent skill bundles of that kind cannot be installed or executed in the
OpenCode host, and per the run's standing answer on this prompt a
commit-pinned copy is vendored here as **reference documentation only**
(recorded in `openspec/changes/add-chemistry-curation/design.md` —
skill-layer adaptation, and design decision #6). Nothing at runtime imports,
executes, or reads anything under `third_party/`; all runtime behaviour comes
from the pinned `medchem` / `datamol` / `rdkit` Python packages locked in
`uv.lock`.

To update: fetch a new upstream commit, replace the tree (excluding `.git`),
and update the commit hash and retrieval date above. A re-pin is a reviewable
event.
