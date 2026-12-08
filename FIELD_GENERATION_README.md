# Field Metadata Generation Analysis - Complete Report

This directory contains a comprehensive analysis of field metadata and the feasibility of programmatically generating `create_physics_prognostics.f90` from metadata and configuration specifications.

## Generated Files (in reading order)

### 0. **CHECKPOINT_SYSTEM_CONTEXT.md** (ESSENTIAL BACKGROUND)
**Architectural context** - Understanding the checkpoint/restart system that drives field configuration
- Reference to key documentation
- Two-call architecture explanation
- Checkpoint flag determines metadata source
- Implications for code generation
- Enhanced schema design recommendations
- Connections between checkpoint logic and original findings

**Read time**: 15 minutes  
**Why first**: Explains the "why" behind many of the findings in the other documents

---

### 1. **GENERATION_SUMMARY.md** (START HERE)
**Executive summary** - Quick overview of findings and recommendations
- Task overview
- Key findings (good news and challenges)
- Statistics and example
- Three implementation options with pros/cons
- Recommended phased approach
- Risk assessment

**Read time**: 10 minutes

---

### 2. **field_metadata_sample.csv**
**Sample data** - 15 representative fields with their metadata
Columns:
- `field_id` - Unique identifier
- `long_name` - Full descriptive name
- `unit` - Physical unit
- `grid_ref` - Grid reference
- `collection` - Collection in Fortran (radiation, chemistry, aerosol, etc.)
- `checkpoint` - Always/Never/Variable checkpoint status
- `empty` - Whether field is an empty placeholder (Yes/No/Variable)
- `function_space` - Whether explicit function space is specified (Yes/No)
- `2d_field` - Whether it's 2D vs 3D
- `advection` - Whether field is advected
- `condition` - Any conditional logic affecting this field
- `comment` - Comment from Fortran code

**Use for**: Understanding field structure and patterns

---

### 3. **generation_issues_identified.csv**
**Issue catalog** - 25 documented code generation challenges
Columns:
- `issue_type` - Type of issue (Conditional Checkpoint, Conditional Empty Flag, Config-Dependent Inclusion)
- `line` - Line number in Fortran file
- `pattern` - Code snippet showing the issue
- `impact` - What aspect of generation this affects
- `recovery_difficulty` - Complexity to handle programmatically (Low/Medium/High)

**Use for**: Understanding implementation obstacles and planning mitigation

---

### 4. **FIELD_GENERATION_ANALYSIS.md** (DETAILED DIVE)
**Comprehensive technical analysis** - In-depth exploration of issues
Sections:
- Data sources and coverage
- Field metadata structure (XML schema)
- Fortran field creation pattern
- 7 major issues identified with examples:
  - Issue A: Missing checkpoint metadata in XML
  - Issue B: Implicit conditional logic
  - Issue C: Variable empty flags
  - Issue D: Dynamic collection assignment
  - Issue E: Missing grid/space information
  - Issue F: Multi-data array membership
  - Issue G: Advection configuration
- Statistics and coverage analysis
- Recommendations for solution phases
- Complexity estimates

**Read time**: 20-30 minutes

---

### 5. **DATA_MODEL.md** (ARCHITECTURE & DESIGN)
**Data model design** - Technical architecture for solution
Sections:
- Current state: What we have today
- Missing connections: Gaps between XML and Fortran
- Three proposed solutions:
  - Option A: Extended XML (single source of truth)
  - Option B: Separate configuration mapping (separated concerns)
  - Option C: Intermediate representation (structured data)
- Recommended phased approach
- Key metrics to track
- Validation strategy
- Maintenance plan

**Read time**: 15 minutes

---

## Quick Facts

| Metric | Value |
|--------|-------|
| Total fields in XML | 410 |
| Fields used in Fortran | 342 (83%) |
| Main issue type | Configuration-dependent logic |
| Checkpoint conditionals | 12 documented |
| Empty flag conditionals | 10 documented |
| Config-dependent includes | 25+ conditional blocks |
| Field categories | 15 (derived, radiation, microphysics, etc.) |
| **Feasibility** | **Medium-High** (doable but non-trivial) |

## Key Findings

### ✓ The Good News
- XML metadata is well-structured and comprehensive
- Field creation follows a consistent pattern
- 83% of fields are referenced in Fortran
- Configuration dependencies are traceable

### ✗ The Challenges
- **Checkpoint logic**: Not in XML, hardcoded in Fortran with 12+ conditional cases
- **Empty flags**: 10+ conditions determine whether field has data
- **Configuration dependencies**: 25+ different conditional rules
- **Missing mappings**: Function spaces, collections, advection not in XML
- **Multi-data arrays**: Some fields belong to arrays not tracked in XML

## Recommended Solution (Phased)

```
Phase 1 (Weeks 1-2):  Catalog all configuration rules
                      ↓
Phase 2 (Weeks 3-4):  Extend XML schema (backward compatible)
                      ↓
Phase 3 (Weeks 5-8):  Build code generator
                      ↓
Phase 4 (Ongoing):    Gradual adoption + incremental validation
```

## Next Steps

1. **Review CHECKPOINT_SYSTEM_CONTEXT.md** (read first!) to understand the architecture
2. **Review FIELD_GENERATION_README.md** to navigate all documents
3. **Read GENERATION_SUMMARY.md** to understand the problem space
4. **Examine field_metadata_sample.csv** to see actual field data
5. **Study FIELD_GENERATION_ANALYSIS.md** for technical details
6. **Use DATA_MODEL.md** to design your solution architecture
7. **Address generation_issues_identified.csv** issues in your design

## For Different Audiences

**For Project Managers**:
- Read: GENERATION_SUMMARY.md
- Focus: "Path Forward" and "Risk Assessment" sections
- Recommendation: Phased approach over 4 phases, 8+ weeks

**For Software Architects**:
- Read: DATA_MODEL.md → FIELD_GENERATION_ANALYSIS.md
- Focus: Options comparison, validation strategy, maintenance plan
- Recommendation: Option B (Separate configuration mapping) is most maintainable

**For Developers**:
- Read: FIELD_GENERATION_ANALYSIS.md → field_metadata_sample.csv → generation_issues_identified.csv
- Focus: Issue types, patterns in issues, field examples
- Recommendation: Start with derived fields (simplest), build incrementally

**For Domain Experts** (Met Office staff):
- Read: generation_issues_identified.csv → FIELD_GENERATION_ANALYSIS.md
- Focus: Validation strategy, special cases
- Recommendation: Review Phase 1 configuration mapping for accuracy

## Questions Answered

**Q: Can we programmatically generate create_physics_prognostics.f90?**
A: Yes, but it requires encoding configuration logic that's currently implicit in Fortran code.

**Q: What's the main challenge?**
A: Not the XML metadata—it's well-structured. The challenge is the 25+ conditional rules that determine how fields are configured based on runtime options.

**Q: How long will it take?**
A: Phased approach over 8+ weeks: mapping (2 weeks) → schema (2 weeks) → generator (4 weeks) → adoption (ongoing).

**Q: What's the risk?**
A: Medium. Main risks are incomplete configuration logic or undetected special cases. Mitigated through comprehensive testing.

**Q: Which approach should we use?**
A: Start with Option B (separate configuration mapping). It's most maintainable and doesn't require changing XML schema immediately.

---

## File Locations

All files are in the repository root:
- `CHECKPOINT_SYSTEM_CONTEXT.md` - Checkpoint/restart architecture context (READ FIRST!)
- `FIELD_GENERATION_README.md` - This file
- `GENERATION_SUMMARY.md` - Executive summary (START HERE)
- `FIELD_GENERATION_ANALYSIS.md` - Detailed analysis
- `DATA_MODEL.md` - Architecture and design
- `field_metadata_sample.csv` - Sample field data (15 fields)
- `generation_issues_identified.csv` - Issue catalog (25 issues)

## Related Source Files

- XML Metadata: `applications/lfric_atm/metadata/lfric_dictionary.xml` (410 fields)
- Fortran Implementation: `science/gungho/source/driver/create_physics_prognostics_mod.F90` (2070 lines)
- Field Spec Module: `science/gungho/source/driver/field_spec_mod.F90`

---

**Analysis Date**: 2026-12-02  
**Total Documentation**: 4 files (45+ KB)  
**Analysis Scope**: 410 XML fields, 342 Fortran references, 2070 lines of code  
**Status**: Complete - Ready for Architecture Review  

For questions or updates, refer to the analysis documents above.
