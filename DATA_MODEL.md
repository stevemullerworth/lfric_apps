# Field Metadata Data Model

## Current State

```
XML Metadata Layer (lfric_dictionary.xml)
├── 410 field definitions
└── Each field has:
    ├── id (primary key)
    ├── name
    ├── long_name (CF convention)
    ├── standard_name (CF convention)
    ├── unit
    ├── grid_ref (references grid definition)
    └── domain_ref (e.g., "face")

Fortran Implementation Layer (create_physics_prognostics_mod.F90)
├── 342 fields referenced via make_spec()
└── Each make_spec() call specifies:
    ├── field id (from XML)
    ├── collection (main%<type>)
    ├── [function_space] (W3, Wtheta, W2, W2H, or implicit)
    ├── [ckp=flag] (checkpoint: .true.|.false.|variable)
    ├── [empty=flag] (placeholder: .true.|.false.|variable)
    ├── [twod=.true.] (2D vs 3D)
    ├── [adv_coll=] (advection collection)
    └── [mult='array']
    
Configuration Layer (fortran config modules)
├── Loaded at runtime
└── Affects:
    ├── Which fields are included
    ├── Checkpoint status (12 cases)
    ├── Empty status (10 cases)
    ├── Function space assignment
    └── Collection assignment
```

## Missing Connections

```
XML → Fortran connections that are IMPLICIT:
├── Grid references → Function spaces (not 1:1 mapping)
├── Field IDs → Collections (must be looked up in Fortran)
├── Field IDs → Checkpoint logic (scattered in if-blocks)
├── Field IDs → Empty logic (scattered in if-blocks)
└── Field IDs → Advection status (inferred from collection type)

Configuration → Fortran connections that are HARDCODED:
├── surface == surface_jules → affects 5+ fields
├── radiation == radiation_socrates → affects 10+ fields
├── chemistry_scheme values → affects 100+ fields
├── boundary_layer == boundary_layer_um → affects 3+ fields
├── cloud == cloud_um → affects several fields
└── aerosol == aerosol_um → affects 50+ fields
```

## Proposed Enhanced Data Model

### Option A: Extended XML

```xml
<field id="albedo_obs_vis" 
       name="albedo_obs_vis"
       long_name="observed_visible_albedo"
       standard_name="visible_albedo"
       unit="1"
       grid_ref="full_level_face_grid">
  
  <!-- NEW: Fortran generation metadata -->
  <collection>radiation</collection>
  <function_space>W3</function_space>
  <is_2d>true</is_2d>
  <advection_collection>none</advection_collection>
  
  <!-- NEW: Configuration dependencies -->
  <checkpoint_rule>
    <condition>surface == surface_jules AND l_albedo_obs</condition>
  </checkpoint_rule>
  
  <empty_rule>
    <condition>NOT l_albedo_obs</condition>
  </empty_rule>
  
  <inclusion_rule>
    <condition>surface == surface_jules AND l_albedo_obs</condition>
  </inclusion_rule>
</field>
```

**Pros**: Single source of truth  
**Cons**: XML gets complex with logic expressions

---

### Option B: Separate Configuration Mapping

```yaml
# config_mapping.yaml

field_configurations:
  radiation:
    checkpoint_rules:
      - condition: "surface == surface_jules AND l_albedo_obs"
        fields: [albedo_obs_vis, albedo_obs_nir]
        checkpoint: variable(checkpoint_flag)
      
      - condition: "radiation == radiation_socrates AND topography != topography_flat"
        fields: [slope_angle, slope_aspect, skyview]
        checkpoint: variable(checkpoint_flag)
      
      - condition: "true"
        fields: [ozone]
        checkpoint: "true"
    
    empty_rules:
      - condition: "NOT l_albedo_obs"
        fields: [albedo_obs_vis, albedo_obs_nir]
        empty: variable(empty_albedo)

  chemistry:
    empty_rules:
      - condition: "chem_scheme == chem_scheme_none"
        fields: [cl, oh, no, no2, o3, ...]
        empty: "true"

field_to_collection:
  albedo_obs_vis: radiation
  ozone: radiation
  cl: chemistry
  oh: chemistry
  ...

field_function_spaces:
  ozone: null  # default
  sw_heating_rate: Wtheta
  sw_down_surf: W3
  ...

field_advection:
  cl: all_gen
  oh: all_gen
  no: all_gen
  ...
```

**Pros**: Separates data from logic, reusable, organized  
**Cons**: Two sources of truth to sync

---

### Option C: Intermediate Representation

```python
# After parsing XML and config_mapping.yaml

field_specs = {
    'albedo_obs_vis': {
        # From XML
        'name': 'albedo_obs_vis',
        'long_name': 'observed_visible_albedo',
        'unit': '1',
        'grid_ref': 'full_level_face_grid',
        
        # From config_mapping
        'collection': 'radiation',
        'function_space': 'W3',
        'is_2d': True,
        
        # Checkpoint logic
        'checkpoint_strategy': 'conditional',
        'checkpoint_condition': {
            'type': 'and',
            'operands': [
                {'type': 'eq', 'var': 'surface', 'value': 'surface_jules'},
                {'type': 'eq', 'var': 'l_albedo_obs', 'value': True}
            ]
        },
        
        # Empty logic
        'empty_strategy': 'conditional',
        'empty_condition': {
            'type': 'not',
            'operand': {'type': 'var', 'name': 'l_albedo_obs'}
        },
        
        # Inclusion logic
        'is_always_included': False,
        'inclusion_condition': {
            'type': 'and',
            'operands': [
                {'type': 'eq', 'var': 'surface', 'value': 'surface_jules'},
                {'type': 'eq', 'var': 'l_albedo_obs', 'value': True}
            ]
        }
    },
    'ozone': {
        'name': 'ozone',
        'collection': 'radiation',
        'checkpoint_strategy': 'always',
        'is_always_included': True,
        # ... etc
    }
}
```

**Pros**: Structured, parseable, can be validated  
**Cons**: Complex to build and maintain

---

## Recommended Approach

**Start Simple, Grow Stepwise**

```
Phase 1: Configuration Mapping (YAML)
├── Document existing rules
├── Create YAML catalog
├── Validate against current code
└── Review with domain experts

Phase 2: Extended XML (Minimal Changes)
├── Add optional <collection> element
├── Add optional <function_space> element
├── Backfill high-priority fields
└── Keep XML schema backward compatible

Phase 3: Conditional Logic (Choose one)
├── Option A: Add conditional expressions to XML
├── Option B: Reference config_mapping.yaml from XML
└── Option C: Use separate logic files per field category

Phase 4: Code Generation
├── Build generator that consumes XML + config_mapping
├── Template-based Fortran generation
├── Gradual replacement starting with derived fields
└── Incremental validation and testing
```

## Key Metrics to Track

| Metric | Current | Target | Timeline |
|--------|---------|--------|----------|
| Fields in XML | 410 | 410 | n/a |
| Fields with collection defined | 0 | 410 | Phase 2 |
| Fields with function space defined | 0 | 410 | Phase 2 |
| Configuration rules cataloged | 0 | 25+ | Phase 1 |
| Fields generated from metadata | 0 | 100+ | Phase 3-4 |
| Test coverage of generated code | 0 | >95% | Phase 4 |

## Validation Strategy

```
For each generated field:
1. Parse generated Fortran
2. Extract field spec
3. Compare against hand-written version
4. Flag any differences

For each conditional block:
1. Enumerate all configuration combinations
2. Generate code for each combination
3. Verify no field is duplicated/missed
4. Run model for sanity check
```

## Maintenance Plan

```
Weekly:
├── Run generator on current XML/config
├── Diff against existing code
└── Flag unexpected changes

On field changes:
├── Update XML metadata
├── Update config_mapping.yaml
├── Regenerate code
├── Review and commit

On config changes:
├── Update config_mapping.yaml
├── Regenerate affected fields
└── Revalidate logic

Quarterly:
├── Review all conditional rules
├── Simplify/consolidate where possible
├── Document new patterns
└── Update generator templates
```

