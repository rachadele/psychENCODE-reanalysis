# Source this file to export the keys of config/paths.env that are not already set,
# plus REPO_ROOT (the root of this checkout).
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export REPO_ROOT
while IFS='=' read -r _k _v; do
  [[ $_k =~ ^[A-Z_][A-Z0-9_]*$ ]] || continue
  [ -n "${!_k+x}" ] || export "$_k=$_v"
done < "$REPO_ROOT/config/paths.env"
unset _k _v
