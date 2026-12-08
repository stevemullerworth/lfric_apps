# Checkpoint System Context

## Important Documentation Reference

**Location**: `documentation/source/user_guide/checkpointing/lfric_atm_checkpoint.rst`

This documentation provides critical context for the field generation analysis. It explains:

1. **Why fields need to be catalogued**: Fields must be explicitly registered with XIOS for checkpoint/restart
2. **The two-call mechanism**: `create_physics_prognostics` is called twice:
   - **First call**: During XIOS context definition (persistor pass) → register checkpoint fields
   - **Second call**: After context definition closes (field_maker pass) → initialize fields
3. **Why XML metadata is essential**: Checkpoint fields MUST have XIOS definitions in `lfric_dictionary.xml`
4. **The role of `make_spec()`**: It returns a field spec that consolidates requirements for each field

## Key Insight: The Checkpoint Flag Determines Field Metadata Source

From the documentation:

> **If the `make_spec` call sets the `ckp` flag**, then it can be assumed that XIOS may need to read or write the field and therefore an XML record for the field will be in the `lfric_dictionary.xml` file. The shape of the field (its function space, number of levels, etc.) can be inferred from the XIOS metadata and does NOT need to be supplied in the `make_spec` argument list.

> **If the `make_spec` call does NOT set the `ckp` flag**, then the field is not checkpointed and there is NO XML record. Additional arguments are required to define the function space, dimensions, etc.

### This Explains Our Finding!

**This directly explains Issue E from the analysis**: "Missing Grid/Space Information in XML"

**Example from the docs**:
```fortran
! Field WITH checkpoint → space info comes from XML
call processor%apply(make_spec('lw_down_surf_rtsi', main%radiation, ckp=checkpoint_flag))

! Field WITHOUT checkpoint → space info MUST be in make_spec call
call processor%apply(make_spec('qcl_at_inv_top', main%turbulence, W3, twod=.true.))
```

## Implications for Code Generation

### Critical Design Decision

When generating `create_physics_prognostics.f90`, the checkpoint flag is not just a metadata attribute—**it's a switch for where field shape information comes from**:

1. **For checkpointed fields**:
   - Function space, grid, dimensions → extracted from XML at runtime
   - `make_spec()` call is minimal: just (field_id, collection, ckp flag)
   - XML definition is REQUIRED

2. **For non-checkpointed fields**:
   - Function space, grid, dimensions → specified in `make_spec()` call
   - No XML definition needed
   - More explicit in Fortran

### Generation Requirements

To properly generate `create_physics_prognostics.f90`, the metadata must capture:

```yaml
fields:
  lw_down_surf_rtsi:
    id: lw_down_surf_rtsi
    collection: radiation
    checkpoint: variable(checkpoint_flag)
    xml_defined: true  # Has definition in lfric_dictionary.xml
    # Space info will be extracted from XML at runtime
  
  qcl_at_inv_top:
    id: qcl_at_inv_top
    collection: turbulence
    checkpoint: false
    xml_defined: false  # NO definition in lfric_dictionary.xml
    function_space: W3  # MUST be specified in make_spec()
    is_2d: true        # MUST be specified in make_spec()
```

## The Two-Call Architecture

```
First Call (Before XIOS context closes)
├─ Processor: persistor_type
├─ Purpose: Register checkpoint fields with XIOS
├─ Implementation: add_field() calls for ckp=.true.|variable fields
└─ File: lfric_xios_metafile_mod.f90

Second Call (After XIOS context closes)
├─ Processor: field_maker_type
├─ Purpose: Initialize fields using XIOS metadata
├─ Implementation: add_real_field() calls for all fields
└─ File: field_maker_mod.F90
```

This two-pass design is important because:
1. **First pass** must run while XIOS context is open to register fields
2. **Second pass** must run after context closes to query XIOS metadata via API

This architectural constraint means:
- The generator must be aware of this two-pass pattern
- Checkpoint field registration (first pass) is simpler than initialization (second pass)
- The same `make_spec()` output is used differently in each pass

## Validation Strategy Enhancement

Based on this understanding, validation should check:

1. **For each checkpointed field**:
   - ✓ Exists in `lfric_dictionary.xml`
   - ✓ Has valid XIOS attributes
   - ✓ `make_spec()` call uses `ckp` flag
   - ✓ No unnecessary space specification

2. **For each non-checkpointed field**:
   - ✓ Does NOT exist in `lfric_dictionary.xml`
   - ✓ `make_spec()` call specifies space/dimensions
   - ✓ Uses appropriate collection

## Code Generator Input Model

Combining the checkpoint system architecture with our earlier analysis:

```
Input 1: lfric_dictionary.xml
  └─ Provides XIOS field definitions
  └─ Lists all checkpointable fields
  └─ Defines grid references, units, dimensions

Input 2: Configuration mapping (YAML)
  ├─ Which fields are included for each config
  ├─ Checkpoint logic: always/never/conditional
  ├─ Empty flag logic
  └─ Collection assignments

Input 3: Non-checkpointed field specs
  ├─ Function space definitions
  ├─ Dimension information
  └─ For fields NOT in lfric_dictionary.xml

Code Generator Logic
  1. For each field in config_mapping:
  2.   If (checkpoint == variable):
  3.     Emit: if (condition) then checkpoint_flag = .true. else ...
  4.   If (xml_defined):
  5.     Emit: call processor%apply(make_spec('field_id', collection, ckp=flag))
  6.   Else:
  7.     Emit: call processor%apply(make_spec('field_id', collection, space, dimensions))
  
Output: create_physics_prognostics_mod.F90
  ├─ First pass code (persistor section)
  ├─ Second pass code (field_maker section)
  └─ All conditional logic preserved
```

## Schema Enhancement Recommendation

Extend configuration mapping to capture checkpoint system requirements:

```yaml
fields:
  albedo_obs_vis:
    # Existing metadata
    id: albedo_obs_vis
    collection: radiation
    
    # Checkpoint system metadata
    checkpointable: true              # Has XML definition
    checkpoint_strategy: conditional
    checkpoint_condition: "surface == surface_jules AND l_albedo_obs"
    
    # For non-checkpointable fields
    function_space: null              # Will be derived from XML
    xml_defined: true
    
  qcl_at_inv_top:
    id: qcl_at_inv_top
    collection: turbulence
    
    checkpointable: false             # No XML definition
    function_space: W3
    is_2d: true
    xml_defined: false
```

## Related Architecture Components

Understanding the checkpoint system reveals important architecture:

1. **persistor_type** (gungho_model_mod.F90)
   - Processes field specs during XIOS context definition
   - Calls `lfric_xios_metafile_mod:add_field` for checkpoint fields

2. **field_maker_type** (field_maker_mod.F90)
   - Processes field specs after context definition
   - Calls `add_real_field` to initialize fields

3. **lfric_xios_metafile_mod.F90**
   - Registers XIOS checkpoint fields
   - Hard-codes `checkpoint_` prefix for field IDs

4. **lfric_dictionary.xml**
   - Master registry of checkpoint-able fields
   - Used by both XIOS and field initialization

## Recommendations

### For the Generator

1. **Be aware of two-pass architecture**
   - Don't generate both passes from same logic
   - Ensure conditional logic is preserved in both passes

2. **Respect checkpoint field definitions**
   - For checkpointed fields, trust XML definitions
   - For non-checkpointed fields, verify space specs are complete

3. **Validate against XML**
   - Cross-reference all checkpointable fields against `lfric_dictionary.xml`
   - Flag any mismatches as errors

### For the Configuration Mapping

1. **Explicitly flag checkpointable fields**
   - Track which fields have XML definitions
   - Distinguish checkpointable from non-checkpointable

2. **Document assumption violations**
   - If a field should be checkpointable but isn't in XML → error
   - If a field isn't checkpointable but specification is sparse → error

3. **Align with XIOS field IDs**
   - Generator should understand `checkpoint_` prefix convention
   - Validate registration will succeed

## Connection to Original Analysis

This context validates several findings from the original analysis:

| Finding | Validation |
|---------|-----------|
| Issue E: Missing function spaces | ✓ By design - XML provides space for checkpoint fields |
| Issue A: Missing checkpoint metadata | ✓ By design - Checkpoint decision affects everything |
| Checkpoint conditionals (12 cases) | ✓ Explained - Determines which fields get registered |
| Empty flag logic (10 cases) | ✓ Important - Affects whether field is included at all |
| Configuration dependencies | ✓ Central to system - Drives field inclusion and checkpoint status |

## Next Steps for Implementation

1. **Review checkpoint system architecture** in detail
2. **Understand XIOS field registration requirements**
3. **Design generator to honor two-pass pattern**
4. **Implement validation against XML and checkpoint assumptions**
5. **Test with actual XIOS context definition**

---

**Note**: This context was found in the checkpoint documentation and provides critical architectural understanding for designing the field generation system. The checkpoint/restart infrastructure is central to understanding why fields are configured the way they are in `create_physics_prognostics.f90`.

**Documentation Source**: `documentation/source/user_guide/checkpointing/lfric_atm_checkpoint.rst` (lines ~100-250)
