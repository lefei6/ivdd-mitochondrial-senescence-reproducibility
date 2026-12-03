$ErrorActionPreference = "Stop"

$root = Split-Path -Parent $PSScriptRoot
$drive = "X:"
$mappedHere = $false

if (-not (Test-Path "$drive\")) {
    subst $drive $root
    $mappedHere = $true
}

try {
    $pythonScripts = Join-Path $env:LOCALAPPDATA "Programs\Python\Python314\Scripts"
    $meekoLigand = Join-Path $pythonScripts "mk_prepare_ligand.exe"
    $meekoReceptor = Join-Path $pythonScripts "mk_prepare_receptor.exe"
    $vina = "C:\CodexTools\vina\vina_1.2.7_win.exe"

    & python "$drive\scripts\prepare_7ehj_receptor.py"

    & $meekoReceptor `
        --read_pdb "$drive\work\7EHJ_chainA_NAD.pdb" `
        -o "$drive\work\7EHJ_receptor" `
        -p "$drive\work\7EHJ_receptor.pdbqt" `
        -j "$drive\work\7EHJ_receptor.json" `
        --box_center -53.783 29.115 19.604 `
        --box_size 24 24 24 `
        -x

    $ligands = @(
        @{ Name = "J49"; Source = "$drive\work\J49_ideal.sdf" },
        @{ Name = "quercetin"; Source = "$drive\work\ligands\quercetin.sdf" },
        @{ Name = "curcumin"; Source = "$drive\work\ligands\curcumin.sdf" },
        @{ Name = "resveratrol"; Source = "$drive\work\ligands\resveratrol.sdf" },
        @{ Name = "metformin"; Source = "$drive\work\ligands\metformin.sdf" }
    )

    foreach ($ligand in $ligands) {
        $name = $ligand.Name
        $source = $ligand.Source
        & $meekoLigand `
            -i $source `
            -o "$drive\work\ligands\${name}_ideal.pdbqt" `
            --charge_model gasteiger

        & $vina `
            --receptor "$drive\work\7EHJ_receptor.pdbqt" `
            --ligand "$drive\work\ligands\${name}_ideal.pdbqt" `
            --center_x -53.783 `
            --center_y 29.115 `
            --center_z 19.604 `
            --size_x 24 `
            --size_y 24 `
            --size_z 24 `
            --exhaustiveness 32 `
            --cpu 8 `
            --out "$drive\work\ligands\${name}_7EHJ_docked.pdbqt" `
            *> "$drive\work\ligands\${name}_7EHJ_vina.log"
    }

    & "$pythonScripts\mk_export.exe" `
        "$drive\work\ligands\J49_7EHJ_docked.pdbqt" `
        -s "$drive\work\ligands\J49_redocked.sdf"

    & python "$drive\scripts\validate_redocking_rmsd.py"
    & python "$drive\scripts\summarize_7ehj_scores.py"
}
finally {
    if ($mappedHere) {
        subst $drive /D
    }
}
