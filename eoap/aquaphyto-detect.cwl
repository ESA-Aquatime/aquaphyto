cwlVersion: v1.0
$namespaces:
  s: https://schema.org/
s:version: 1.0.0
s:softwareVersion: 1.0.0
schemas:
  - http://schema.org/version/9.0/schemaorg-current-http.rdf
$graph:
  - class: Workflow
    id: aquaphyto-detect
    label: xcengine notebook
    doc: xcengine notebook
    requirements: []
    inputs:
      apply_chl_qc:
        label: apply_chl_qc
        doc: apply_chl_qc
        type: boolean
        default: false
      asset_key:
        label: asset_key
        doc: asset_key
        type: string
        default: spectra
      cyano_smooth_fwhm:
        label: cyano_smooth_fwhm
        doc: cyano_smooth_fwhm
        type: double
        default: 10.0
      detection:
        label: detection
        doc: detection
        type: string
        default: cyano
      noon_max_offset_hours:
        label: noon_max_offset_hours
        doc: noon_max_offset_hours
        type: double
        default: 3.0
      savename:
        label: savename
        doc: savename
        type: string
        default: ''
      sensor:
        label: sensor
        doc: sensor
        type: string
        default: hypstar
      spectra_input:
        label: spectra_input
        doc: spectra_input
        type: Directory
        default:
          class: Directory
          location: null
    outputs:
      - id: stac_catalog
        type: Directory
        outputSource:
          - run_script/results
    steps:
      run_script:
        run: '#xce_script'
        in:
          apply_chl_qc: apply_chl_qc
          asset_key: asset_key
          cyano_smooth_fwhm: cyano_smooth_fwhm
          detection: detection
          noon_max_offset_hours: noon_max_offset_hours
          savename: savename
          sensor: sensor
          spectra_input: spectra_input
        out:
          - results
  - class: CommandLineTool
    id: xce_script
    requirements:
      DockerRequirement:
        dockerPull: ghcr.io/esa-aquatime/aquaphyto-detect:latest
    hints:
      DockerRequirement:
        dockerPull: ghcr.io/esa-aquatime/aquaphyto-detect:latest
    baseCommand:
      - /usr/local/bin/_entrypoint.sh
      - python
      - /home/mambauser/execute.py
    arguments:
      - --batch
      - --eoap
    inputs:
      apply_chl_qc:
        label: apply_chl_qc
        doc: apply_chl_qc
        type: boolean
        default: false
        inputBinding:
          prefix: --apply-chl-qc
      asset_key:
        label: asset_key
        doc: asset_key
        type: string
        default: spectra
        inputBinding:
          prefix: --asset-key
      cyano_smooth_fwhm:
        label: cyano_smooth_fwhm
        doc: cyano_smooth_fwhm
        type: double
        default: 10.0
        inputBinding:
          prefix: --cyano-smooth-fwhm
      detection:
        label: detection
        doc: detection
        type: string
        default: cyano
        inputBinding:
          prefix: --detection
      noon_max_offset_hours:
        label: noon_max_offset_hours
        doc: noon_max_offset_hours
        type: double
        default: 3.0
        inputBinding:
          prefix: --noon-max-offset-hours
      savename:
        label: savename
        doc: savename
        type: string
        default: ''
        inputBinding:
          prefix: --savename
      sensor:
        label: sensor
        doc: sensor
        type: string
        default: hypstar
        inputBinding:
          prefix: --sensor
      spectra_input:
        label: spectra_input
        doc: spectra_input
        type: Directory
        default:
          class: Directory
          location: null
        inputBinding:
          prefix: --spectra-input
    outputs:
      results:
        type: Directory
        outputBinding:
          glob: .
