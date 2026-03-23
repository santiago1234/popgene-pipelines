#!/usr/bin/env python3
"""
Patch a migration rate in a Demes model YAML file.

Usage:
    python patch_migration.py model_m1.yaml 10 1e-4 model_m1_patched.yaml
    
Arguments:
    demes_file      : input Demes model YAML
    migration_idx   : 0-based index of the migration to patch
    rate_value      : new migration rate value
    output_file     : output patched YAML file
"""

import sys
import copy
import demes

def main():
    if len(sys.argv) != 5:
        print("Usage: python patch_migration.py <demes_file> <migration_idx> <rate_value> <output_file>")
        sys.exit(1)

    demes_file    = sys.argv[1]
    migration_idx = int(sys.argv[2])
    rate_value    = float(sys.argv[3])
    output_file   = sys.argv[4]

    # --- Cargar modelo ---
    model_dict = demes.load_asdict(demes_file)

    # --- Verificar que el índice existe ---
    n_mig = len(model_dict.get('migrations', []))
    if migration_idx >= n_mig:
        print(f"[error] migration_idx {migration_idx} fuera de rango (modelo tiene {n_mig} migraciones)")
        sys.exit(1)

    # --- Mostrar valor actual ---
    old_rate = model_dict['migrations'][migration_idx]['rate']
    print(f"Migración [{migration_idx}]: {model_dict['migrations'][migration_idx]}")
    print(f"Tasa actual : {old_rate:.4e}")
    print(f"Tasa nueva  : {rate_value:.4e}")

    # --- Parchear ---
    patched = copy.deepcopy(model_dict)
    patched['migrations'][migration_idx]['rate'] = rate_value

    # --- Validar ---
    try:
        graph = demes.Graph.fromdict(patched)
    except Exception as e:
        print(f"[error] Modelo inválido después del parche: {e}")
        sys.exit(1)

    # --- Guardar ---
    demes.dump(graph, output_file, simplified=True)
    print(f"Modelo guardado: {output_file} ✓")

if __name__ == '__main__':
    main()
