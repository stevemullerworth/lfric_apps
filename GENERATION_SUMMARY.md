# Field Metadata Generation - Executive Summary

## Task

Tabulate metadata for a sample of fields from XML metadata files and their control logic in Fortran code, to understand what it would take to programmatically generate `create_physics_prognostics.f90`.

## Deliverables

Three files have been created in the repository root:

1. **`field_metadata_sample.csv`** - 15-field sample with XML metadata and Fortran control parameters
2. **`generation_issues_identified.csv`** - 25 identified code generation challenges
3. **`FIELD_GENERATION_ANALYSIS.md`** - Detailed analysis of metadata structure and issues

## Quick Summary

### The Good News ✓

- **342 of 410 fields** (83%) are referenced in the Fortran code
- Field metadata is **well-structured in XML** (id, name, long_name, standard_name, unit, grid_ref)
- Field creation follows a **consistent pattern** using `make_spec()` calls
- Field inclusion **primarily depends on configuration options**, which are traceable

### The Challenges ✗

**Primary Issue: Configuration-Dependent Logic**

The Fortran code makes extensive use of runtime configuration flags to decide:

1. **Whether to include a field** (~25 conditional blocks)
   - Examples: `if (surface == surface_jules .and. l_albedo_obs) then`
   - Affects: Checkpoint status, empty status, collection assignment

2. **Field checkpoint status** (12 documented cases)
   - Some fields: always checkpointed
   - Some fields: never checkpointed
   - Some fields: conditionally checkpointed based on configuration
   - **This logic is NOT in the XML** - it's purely in Fortran

3. **Field empty status** (10 documented cases)
   - Some fields: placeholder with no data
   - Determined at runtime by: chemistry config, aerosol config, radiation config, etc.
   - **This logic is NOT in the XML**

4. **Missing function space info**
   - Fortran uses: `Wtheta`, `W3`, `W2`, `W2H` function spaces
   - XML has: `grid_ref` attributes that don't directly map to function spaces
   - Some function spaces are explicit, some are implicit defaults

5. **Multi-data array membership**
   - Some fields belong to arrays like `surface_tiles`
   - Not tracked in XML

6. **Advection collection assignment**
   - Chemistry/aerosol fields typically use `adv%all_gen` or `adv%last_gen`
   - Not explicitly recorded in XML

## Statistics

| Metric | Value |
|--------|-------|
| Total fields in XML | 410 |
| Fields referenced in Fortran | 342 (83%) |
| Conditional logic blocks | 25+ |
| Configuration-dependent checkpoints | 12 |
| Configuration-dependent empty flags | 10 |
| Field categories | 15 (derived, radiation, microphysics, aerosol, etc.) |

## Example: Why It's Complex

**Single field example: `albedo_obs_vis`**

```xml
<!-- In XML: Just metadata -->
<field id="albedo_obs_vis" name="albedo_obs_vis" 
       long_name="observed_visible_albedo" unit="1" 
       domain_ref="face" />
```

```fortran
! In Fortran: Multiple conditional dependencies
if (surface == surface_jules .and. l_albedo_obs) then
  checkpoint_flag = .true.
else
  checkpoint_flag = .false.
end if
call processor%apply(make_spec('albedo_obs_vis', main%radiation,
    ckp=checkpoint_flag, empty = (.not. l_albedo_obs) ))
```

To generate this, you must:
1. Know that field goes to `main%radiation` collection
2. Know it depends on `surface == surface_jules` AND `l_albedo_obs` flags
3. Know checkpoint logic: enabled only when BOTH conditions true
4. Know empty logic: empty when `l_albedo_obs` is false
5. Manage the intermediate variable `checkpoint_flag`

**This requires encoding business logic**, not just parsing metadata.

## Path Forward

### Option 1: Enhance XML Schema (Low Risk)

Add configuration-aware metadata to XML:

```xml
<field id="albedo_obs_vis" ... >
  <function_space>W3</function_space>
  <collection>radiation</collection>
  <checkpoint_condition>
    surface == surface_jules .AND. l_albedo_obs
  </checkpoint_condition>
  <empty_condition>
    .NOT. l_albedo_obs
  </empty_condition>
</field>
```

**Pros**: 
- Keeps all metadata in one place
- Explicit and clear
- Scales well

**Cons**:
- XML becomes complex with boolean expressions
- Need parser for condition expressions

### Option 2: Separate Configuration Mapping (Medium Risk)

Create a configuration DSL/file that maps:
- Configuration options → fields affected
- Checkpoint rules → conditions
- Empty rules → conditions

```yaml
checkpoint_rules:
  - condition: "surface == surface_jules AND l_albedo_obs"
    fields: [albedo_obs_vis, albedo_obs_nir]
  
  - condition: "radiation == radiation_socrates AND topography != topography_flat"
    fields: [slope_angle, slope_aspect, skyview]
```

**Pros**:
- Separates concerns
- Configuration mapping is reusable
- Easier to understand at high level

**Cons**:
- Another file to maintain
- Risk of drift between mapping and actual code

### Option 3: Code Templating + Conditional Blocks (Medium Risk)

Generate Fortran using Jinja2 or similar, with embedded conditionals:

```fortran
! This is generated from metadata + configuration rules
{% for field in fields_in_radiation_collection %}
{% if field.checkpoint_condition %}
if ({{ field.checkpoint_condition }}) then
  checkpoint_flag = .true.
else
  checkpoint_flag = .false.
end if
{% endif %}
call processor%apply(make_spec('{{ field.id }}', main%{{ field.collection }}, ...))
{% endfor %}
```

**Pros**:
- Output looks natural
- Can preserve hand-written comments and structure

**Cons**:
- Complex template logic needed
- Harder to debug generated code
- Must ensure valid Fortran syntax

## Recommended Approach

**Phased Implementation:**

1. **Phase 1 (Weeks 1-2)**: Catalog current logic
   - Document all configuration rules
   - Create configuration mapping (YAML/JSON)
   - Validate against current code

2. **Phase 2 (Weeks 3-4)**: Extend XML
   - Add optional fields to schema (backward compatible)
   - Populate for high-value field categories (chemistry, aerosols, radiation)
   - Create validation schema

3. **Phase 3 (Weeks 5-8)**: Build generator
   - Start with derived fields (simplest case)
   - Progressively add conditional logic
   - Validate generated code at each step

4. **Phase 4 (Ongoing)**: Gradual adoption
   - Replace hand-written sections incrementally
   - Test thoroughly for regressions
   - Maintain manual overrides for special cases

## Risk Assessment

| Risk | Likelihood | Impact | Mitigation |
|------|-----------|--------|-----------|
| Configuration logic is incomplete | Medium | Critical | Extensive testing, diff review |
| Generated code is hard to maintain | Low | Medium | Good comments, validation |
| Schema changes break existing code | Low | Medium | Backward compatible design |
| Performance/correctness regressions | Low | Critical | Comprehensive test suite |

## Questions to Address

1. Are all 25 configuration rules documented and stable?
2. Are there undocumented or dynamically computed field configurations?
3. How often does the field list or logic change?
4. What's the testing strategy for generated code?
5. How will you handle special cases or manual overrides?

## Conclusion

**Programmatic generation is feasible but non-trivial.** The main challenge is not the metadata extraction—it's encoding the conditional logic that determines how fields are configured based on runtime options.

A phased approach starting with schema enhancement and configuration mapping is recommended, followed by incremental code generation starting with the simplest field categories.

---

**Analysis Date**: 2026-12-02  
**Files Generated**: 3  
**Fields Analyzed**: 15 (sample) of 342 total  
**Configuration Issues Found**: 25
