# Why Field Shape Cannot Be Inferred From Diagnostic XML

## The Question

Non-checkpointed fields ARE defined in XML (e.g., `field_def_diags.xml`), with IDs like `radiation__sw_heating_rate`. But unlike checkpoint fields, the shape information cannot be inferred from these XML definitions during code generation. Why?

## The Answer: Timing and XIOS Context State

### The Key Insight: Two Different Ways of Accessing XML

**Checkpoint fields**:
1. Defined in `lfric_dictionary.xml`
2. Registered with XIOS during context initialization (first pass)
3. Field shape extracted via XIOS API **after context definition closes** (second pass)
4. The XIOS API provides access to the full field definition metadata

**Diagnostic (non-checkpointed) fields**:
1. Defined in `field_def_diags.xml` (and `field_def_initial_diags.xml`, etc.)
2. Included in the XIOS context definition
3. BUT they are **not registered via XIOS API calls** during initialization
4. The diagnostic XML files are "included" statically in `iodef.xml`

### The Critical Constraint: When Information Is Needed

From the checkpoint documentation:

> For fields that may be checkpointed, the information from `lfric_dictionary.xml` is extracted using the **XIOS API**. This can only be done **after the context definition has been closed**. That is why this call is done separately from the first call.

This reveals the architectural constraint:

**During `create_physics_prognostics` (second call), when we need to initialize fields:**
- For checkpointed fields: We can query XIOS via API to get metadata
- For diagnostic fields: We cannot query XIOS via API in the same way

### Why Can't We Query Diagnostic Fields?

The diagnostic XML files are included statically in `iodef.xml`:
```xml
<field_definition src="../metadata/lfric_dictionary.xml"/>
<field_definition src="../metadata/field_def_diags.xml"/>
<field_definition src="../metadata/field_def_initial_diags.xml"/>
```

But there is **no corresponding registration mechanism** like there is for checkpoint fields. The checkpoint registration happens explicitly:

```fortran
! In persistor pass (first call, during XIOS context definition)
call add_field('checkpoint_field_id', ...)  ! Explicitly registers with XIOS

! In field_maker pass (second call, after context definition)
! Can query XIOS API for metadata
field_info = xios_get_field_attributes('checkpoint_field_id')
```

For diagnostic fields, there's no explicit registration call that happens, so there's no handle to query the metadata via XIOS API.

### The Structural Problem

```
Checkpoint fields:
  ┌─────────────────────────────────────────┐
  │ XIOS Context Definition (First Pass)    │
  │  └─ add_field() registers checkpoint    │
  │     fields with XIOS                    │
  └─────────────────────────────────────────┘
              ↓
  ┌─────────────────────────────────────────┐
  │ Context Closes                          │
  └─────────────────────────────────────────┘
              ↓
  ┌─────────────────────────────────────────┐
  │ Field Initialization (Second Pass)      │
  │  └─ Query XIOS API for checkpoint       │
  │     fields to get metadata              │
  └─────────────────────────────────────────┘

Diagnostic fields:
  ┌─────────────────────────────────────────┐
  │ XIOS Context Definition (First Pass)    │
  │  └─ Static XML inclusion of field_def_  │
  │     diags.xml (no API calls)            │
  └─────────────────────────────────────────┘
              ↓
  ┌─────────────────────────────────────────┐
  │ Context Closes                          │
  └─────────────────────────────────────────┘
              ↓
  ┌─────────────────────────────────────────┐
  │ Field Initialization (Second Pass)      │
  │  └─ CANNOT query XIOS API for           │
  │     diagnostic fields (no handle)       │
  │  └─ Must get metadata from Fortran      │
  │     make_spec() arguments               │
  └─────────────────────────────────────────┘
```

## The Design Rationale

This design choice makes sense because:

1. **Checkpoint fields are special**: They need to persist across timesteps and be restored. This requires explicit XIOS registration so they can be checkpointed/restored reliably.

2. **Diagnostic fields are ephemeral**: They exist only during a timestep for analysis/output purposes. They don't need to persist, so there's no need for explicit XIOS registration.

3. **Separation of concerns**: 
   - Checkpointing is model infrastructure (critical path)
   - Diagnostics are analysis/output (optional)
   - Keeping them separate reduces coupling

4. **Flexibility**: New diagnostic fields can be added to `field_def_diags.xml` without touching Fortran code, as long as they're queried through static XML inclusion.

## Why The Naming Convention Matters

The naming convention `collection__field_name` (e.g., `radiation__sw_heating_rate`) serves a critical purpose:

**It allows Fortran code to match diagnostic field definitions without needing XIOS API access:**

```fortran
! In Fortran
call processor%apply(make_spec('sw_heating_rate', main%radiation, Wtheta))

! The field_maker processes this and looks for XML with id:
! "radiation__sw_heating_rate" in field_def_diags.xml

! The developer/code-generator MUST know this naming convention
! and provide explicit Fortran arguments (space, dimensions, etc.)
```

This is a **workaround** for the fact that the diagnostic XML information cannot be queried at runtime via XIOS API.

## Implications for Code Generation

For the code generator, this means:

### For Checkpointed Fields:
✓ Can potentially be inferred from XML at runtime (if we have XIOS API access)
✓ Minimal Fortran specification needed
✓ But we still need to know WHICH fields are checkpointed

### For Diagnostic Fields:
✗ Cannot be inferred from XML via XIOS API at runtime
✗ MUST be specified explicitly in Fortran make_spec() calls
✗ Generator must include:
  - Function space (W3, Wtheta, etc.)
  - 2D/3D information (twod=.true.|.false.)
  - Any other shape information

## The Root Cause: Architectural Timing Mismatch

```
Needed information:
  - Field collection (from make_spec parameter)
  - Function space (from XML? from Fortran?)
  - Grid reference (from XML? from Fortran?)
  - Dimensions (from XML? from Fortran?)

Available at different times:
  During make_spec() call:
    ✓ Collection name
    ✓ Fortran arguments (if provided)
    ✗ XML metadata (may not be accessible)

  After context definition closes:
    ✓ Collection name
    ✓ Fortran arguments (if provided)
    ✓ Checkpoint field metadata (via XIOS API)
    ✗ Diagnostic field metadata (not registered with XIOS)
```

## Solution For Code Generation

To generate `create_physics_prognostics.f90` correctly:

1. **For checkpointed fields**:
   - Use XML metadata from `lfric_dictionary.xml` as reference
   - In generated code, only specify: (field_id, collection, ckp=flag)
   - Trust that XIOS will provide the shape information

2. **For diagnostic fields**:
   - **Cannot rely on XIOS API** - must provide explicit Fortran arguments
   - Use XML metadata from `field_def_diags.xml` as reference for validation
   - In generated code, must specify: (field_id, collection, function_space, [twod, ...])
   - The generator must extract function space from the diagnostic XML files

3. **Configuration mapping must distinguish**:
   ```yaml
   checkpointable_fields:
     - id: albedo_obs_vis
       collection: radiation
       # Function space inferred from XML at runtime
       checkpoint: variable(checkpoint_flag)
   
   diagnostic_fields:
     - id: sw_heating_rate
       collection: radiation
       # Function space MUST be specified in Fortran
       function_space: Wtheta
       is_2d: false
       # Reference for validation
       xml_id: radiation__sw_heating_rate
   ```

## Why This Design Works

**It's actually a clever design that:**
1. Keeps checkpoint infrastructure efficient and reliable
2. Allows diagnostic fields to be configurable and flexible
3. Forces explicit specification of diagnostic fields in Fortran (which makes dependencies clear)
4. Avoids the need to parse XIOS-internal state for diagnostic purposes

**But for code generation, it means:**
- We CANNOT fully infer everything from XML
- We MUST include explicit Fortran field specifications for diagnostics
- We MUST track which fields are checkpointable vs diagnostic
- We MUST include both XML sources in our metadata mapping

---

## Summary

**The core reason:** Diagnostic fields are not registered with XIOS via API calls during context initialization, only included statically in XML. Therefore, their metadata cannot be queried via XIOS API in the second pass when fields are initialized.

**The implication:** Unlike checkpoint fields where shape can be extracted from XIOS metadata, diagnostic fields must have their shape information explicitly provided in the Fortran `make_spec()` call, which means the code generator must include this information from the diagnostic XML files OR derive it from the naming convention and field collection.

This is a **hard architectural constraint** that cannot be worked around without changing how XIOS field registration works.
