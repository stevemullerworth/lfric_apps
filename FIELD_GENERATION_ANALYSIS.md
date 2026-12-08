# Field Metadata Generation Analysis

## Overview

This document summarizes findings from attempting to tabulate field metadata from XML and their control logic in the Fortran code, with the goal of understanding how to programmatically generate `create_physics_prognostics.f90`.

## Data Sources

- **XML Metadata**: `applications/lfric_atm/metadata/lfric_dictionary.xml` (410 fields)
- **Fortran Implementation**: `science/gungho/source/driver/create_physics_prognostics_mod.F90` (2070 lines)
- **Field Specifications**: `science/gungho/source/driver/field_spec_mod.F90` (defines field spec type)

## Key Findings

### 1. Field Metadata Structure (XML)

Each field in `lfric_dictionary.xml` has:
- `id`: Unique identifier (used as the primary key)
- `name`: Display name
- `long_name`: Full descriptive name
- `standard_name`: CF convention name
- `unit`: Physical unit
- `grid_ref`: Grid reference (e.g., `full_level_face_grid`)
- `domain_ref`: Domain reference (e.g., `face`)

**Example**:
```xml
<field id="theta" name="theta" long_name="air_potential_temperature" 
       standard_name="air_potential_temperature" unit="K" 
       grid_ref="full_level_face_grid" />
```

### 2. Fortran Field Creation Pattern

Fields are created using `make_spec()` and applied via `processor%apply()`:

```fortran
call processor%apply(make_spec('field_id', collection, [space], [params]))
```

**Common parameters**:
- **Collection**: `main%<type>` where type ∈ {derived, radiation, microphysics, electric, orography, turbulence, convection, cloud, surface, soil, snow, chemistry, aerosol, stph, lbc, none}
- **Function space**: `Wtheta`, `W3`, `W2`, `W2H` (optional)
- **Checkpoint**: `ckp=.true.|.false.|variable_name`
- **Empty**: `empty=.true.|.false.|(.not. condition)`
- **2D field**: `twod=.true.`
- **Advection**: `if_adv => if_advected` reference in collection
- **Multi-data**: `mult='array_name'`

### 3. Issues Identified for Programmatic Generation

#### Issue A: **Missing Checkpoint Metadata in XML**

**Problem**: The XML files do not contain checkpoint information. This is determined purely in Fortran code using runtime conditions.

**Examples**:
```fortran
! Sometimes always checkpointed
call processor%apply(make_spec('ozone', main%radiation, ckp=.true.))

! Sometimes conditional
if (surface == surface_jules .and. l_albedo_obs) then
  checkpoint_flag = .true.
else
  checkpoint_flag = .false.
end if
call processor%apply(make_spec('albedo_obs_vis', main%radiation, 
    ckp=checkpoint_flag, empty = (.not. l_albedo_obs) ))
```

**Impact**: Cannot generate checkpoint flags without encoding configuration logic.

#### Issue B: **Implicit Conditional Logic**

**Problem**: Field inclusion and configuration depends on configuration flags that are not in the XML.

**Examples**:
```fortran
if (surface == surface_jules .and. l_albedo_obs) then
  ! albedo_obs_vis, albedo_obs_nir included with specific checkpoint logic

if (radiation == radiation_socrates .and. topography /= topography_flat) then
  ! slope_angle, slope_aspect, skyview included with checkpoint

if (chemistry_scheme == chem_scheme_strattrop) then
  ! 300+ chemistry fields conditionally included
```

**Impact**: Need to encode all these conditions to generate correct field set.

#### Issue C: **Variable Empty Flags**

**Problem**: "Empty" status (whether a field has actual data or is just a placeholder) depends on runtime configuration flags.

**Examples**:
```fortran
call processor%apply(make_spec('cl', main%chemistry, empty=is_empty, ...))
! where is_empty is set based on configuration earlier in the subroutine

call processor%apply(make_spec('emiss_bc_fossil', main%aerosol, 
    empty=is_empty, ckp=checkpoint_GC3, ...))
```

**Impact**: Cannot generate without encoding the logic that determines `is_empty`.

#### Issue D: **Dynamic Collection Assignment**

**Problem**: Some fields' collection assignment depends on configuration.

**Example** (from radiation fields):
```fortran
if (l_inc_radstep) then
  call processor%apply(make_spec('sw_heating_rate_rts', main%radiation, ...))
  call processor%apply(make_spec('lw_heating_rate_rts', main%radiation, ...))
else
  call processor%apply(make_spec('sw_heating_rate', main%radiation, ...))
  call processor%apply(make_spec('lw_heating_rate', main%radiation, ...))
end if
```

**Impact**: The same field may be named differently or included conditionally based on configuration.

#### Issue E: **Missing Grid/Space Information in XML**

**Problem**: Function space (W2, W3, Wtheta, etc.) is not in XML but is in Fortran.

**Current XML**:
```xml
<field id="ozone" ... grid_ref="?" />
```

**How it's used in Fortran**:
```fortran
call processor%apply(make_spec('ozone', main%radiation, ckp=.true.))
! No explicit space → uses default
```

**vs.**
```fortran
call processor%apply(make_spec('sw_heating_rate', main%radiation, Wtheta))
! Explicit Wtheta space
```

**Impact**: Would need to add function space information to XML or derive it from grid references.

#### Issue F: **Multi-data/Array Membership**

**Problem**: Some fields belong to multi-data arrays (e.g., `surface_tiles`) but this isn't in XML.

**Example**:
```fortran
call processor%apply(make_spec('lw_up_tile', main%radiation, W3,
    mult='surface_tiles', twod=.true.))
```

**Impact**: Need to track array membership separately or enhance XML schema.

#### Issue G: **Advection Configuration**

**Problem**: Advection collection assignment varies by field type and configuration.

**Current CSV shows**:
- Chemistry fields: `advection=Yes`
- Radiation fields: `advection=No`
- Aerosol fields: Mixed

**Code pattern**:
```fortran
call processor%apply(make_spec('cl', main%chemistry, empty=is_empty, 
    adv_coll=adv%all_gen, ...))
```

**Impact**: Need to encode which fields are advected and in which collection.

### 4. Generated Sample CSV

A sample of 15 fields has been extracted showing:
- Field ID and metadata from XML
- Collection in which it's placed
- Checkpoint status (Always/Never/Variable)
- Empty status (Yes/No/Variable)
- Function space requirements
- 2D field status
- Advection status
- Conditional logic (if present)
- Associated comments

**File**: `field_metadata_sample.csv`

### 5. Statistics

- **Total fields in XML**: 410
- **Fields referenced in Fortran**: 342 (83%)
- **Field categories**:
  - Chemistry: ~100 fields
  - Aerosol: ~50 fields
  - Radiation: ~40 fields
  - Soil: ~30 fields
  - Surface: ~25 fields
  - Other: ~100 fields

## Recommendations for Programmatic Generation

### Phase 1: Metadata Enhancement

1. **Extend XML Schema** to include:
   ```xml
   <field id="theta" ... >
     <function_space>W3</function_space>
     <collection>derived</collection>
     <checkpoint_strategy>always|never|conditional</checkpoint_strategy>
     <advection_collection>all_gen|last_gen|none</advection_collection>
     <empty_condition>l_chem_enabled</empty_condition>
   </field>
   ```

2. **Create a configuration mapping** document that specifies:
   - Which configuration flags affect which fields
   - Checkpoint logic for each field
   - Function space assignments
   - Advection collection assignments

### Phase 2: Code Generation

1. **Build an intermediate representation**:
   - Parse XML to get base metadata
   - Merge with configuration mapping
   - Resolve all conditionals

2. **Generate Fortran**:
   - Template-based generation
   - Handle conditional logic via if-blocks
   - Preserve comments and organization

3. **Validation**:
   - Parse the generated `.F90` with a Fortran parser
   - Compare against hand-written version (initially)
   - Test against full model run

### Phase 3: Maintenance

1. **Document configuration assumptions**:
   - Each conditional block should reference a configuration option
   - Each field should have a comment explaining why it's included

2. **Automated testing**:
   - Unit tests for field inclusion logic
   - Regression tests comparing generated vs. reference code

## Complexity Estimates

| Aspect | Complexity | Comments |
|--------|-----------|----------|
| Field metadata extraction | Low | Direct XML parsing |
| Checkpoint logic | High | Requires encoding 20+ conditional rules |
| Empty flag logic | High | 10+ different conditions |
| Advection assignment | Medium | Mostly field-type based |
| Function space assignment | Medium | Could derive from grid refs + config |
| Multi-data array tracking | Medium | Need catalog of array memberships |
| Code generation | Medium | Template system + comment preservation |
| Testing/validation | High | Need to ensure parity with hand-written code |

## Next Steps

1. Create an extended metadata schema that captures:
   - Function spaces
   - Collection assignments
   - Checkpoint/empty conditions (as expressions or flags)

2. Build a configuration mapping document that lists all conditional logic

3. Create a code generator that uses these as inputs to produce Fortran

4. Gradually move fields from hand-written to generated, validating each step

---

**Generated**: 2026-12-02  
**Analysis Tool**: Python + regex parsing  
**Sample Fields**: 15 of 342 total
