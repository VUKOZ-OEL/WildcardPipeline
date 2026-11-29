#!/usr/bin/env bash
# Shared S3 shapefile discovery and selection; sourced by Run.sh and RunAll.sh.
# The caller provides s5(), POLYGON_REMOTE_PREFIX, POLYGON_MATCH_DROP_SUFFIX,
# and POLYGON_SHP_FILENAME; S3_POLYGON_FILES is populated once per job.

wildcard_s3_object_uri() {
  # s5cmd ls output differs across versions/endpoints: some list bare names,
  # some return paths relative to the bucket or prefix, others full s3:// URLs.
  local prefix="${1%/}" key="$2" bucket prefix_path last_dir parent_path
  key="${key%$'\r'}"
  [[ -n "$key" && "$key" != /* && "$key" != ../* ]] || return 1
  if [[ "$key" == s3://* ]]; then printf '%s' "$key"; return 0; fi
  if [[ "$prefix" != s3://*/* ]]; then echo "ERROR: Invalid S3 prefix: $prefix" >&2; return 2; fi
  bucket="${prefix#s3://}"; bucket="${bucket%%/*}"
  prefix_path="${prefix#s3://$bucket/}"
  last_dir="${prefix_path##*/}"
  if [[ "$key" == "$bucket/"* ]]; then
    printf 's3://%s' "$key"
  elif [[ "$key" == "$prefix_path/"* ]]; then
    printf 's3://%s/%s' "$bucket" "$key"
  elif [[ "$prefix_path" == */* && "$key" == "$last_dir/"* ]]; then
    parent_path="${prefix_path%/*}"
    printf 's3://%s/%s/%s' "$bucket" "$parent_path" "$key"
  else
    printf '%s/%s' "$prefix" "$key"
  fi
}

wildcard_derive_site_id() {
  local stem="$1" marker="${SITE_ID_STRIP_MARKER:-}" result
  result="$stem"
  if [[ -n "$marker" && "$stem" == *"$marker"* ]]; then
    result="${stem%%"$marker"*}"
    # A double underscore before _ULS must not leave a trailing underscore.
    if [[ "$marker" == _* ]]; then result="${result%_}"; fi
  fi
  printf '%s' "${SITE_ID_OVERRIDE:-$result}"
}

wildcard_list_polygons() {
  local listing key pattern
  local -a collected=()
  # Some s5cmd versions match nested paths with '*'; others require explicit
  # nested glob levels. Combine both without downloading unrelated objects.
  for pattern in '*' '*/*' '*/*/*' '*/*/*/*'; do
    listing="$(s5 ls "${POLYGON_REMOTE_PREFIX%/}/$pattern" 2>/dev/null || true)"
    while IFS= read -r key; do
      if [[ "${key,,}" == *.shp ]]; then collected+=("$(wildcard_s3_object_uri "$POLYGON_REMOTE_PREFIX" "$key")"); fi
    done < <(printf '%s\n' "$listing" | sed -E 's/^[^[:space:]]+[[:space:]]+[^[:space:]]+[[:space:]]+[^[:space:]]+[[:space:]]+//')
  done
  if ((${#collected[@]} == 0)); then
    echo "ERROR: Cannot discover .shp files under $POLYGON_REMOTE_PREFIX" >&2
    return 1
  fi
  mapfile -t S3_POLYGON_FILES < <(printf '%s\n' "${collected[@]}" | sort -u)
  echo "Indexed ${#S3_POLYGON_FILES[@]} polygon shapefiles under $POLYGON_REMOTE_PREFIX" >&2
}

wildcard_find_exact_polygon() {
  local wanted="$1" key match_count=0 picked=""
  for key in "${S3_POLYGON_FILES[@]}"; do
    if [[ "$key" == "$wanted" || "${key##*/}" == "$wanted" || "$key" == "${POLYGON_REMOTE_PREFIX%/}/$wanted" ]]; then
      match_count=$((match_count + 1))
      picked="$key"
    fi
  done
  if ((match_count > 1)); then
    echo "ERROR: Ambiguous polygon name '$wanted': $match_count remote paths found" >&2
    return 3
  fi
  if ((match_count == 1)); then printf '%s' "$picked"; return 0; fi
  return 1
}

wildcard_select_polygon() {
  local laz_stem="$1" site_id="$2" candidate resolved rc suffix="${POLYGON_MATCH_DROP_SUFFIX:-}"
  local -a candidates=()
  # Explicit manual polygon path/name has the HIGHEST priority; never fall back.
  if [[ -n "${POLYGON_SHP_FILENAME:-}" ]]; then
    if resolved="$(wildcard_find_exact_polygon "$POLYGON_SHP_FILENAME")"; then
      printf '%s' "$resolved"; return 0
    fi
    echo "ERROR: Explicit polygon not found: $POLYGON_SHP_FILENAME" >&2
    return 3
  fi
  candidates+=("${laz_stem}.shp")
  [[ "${site_id}.shp" != "${laz_stem}.shp" ]] && candidates+=("${site_id}.shp")
  if [[ -n "$suffix" && "$laz_stem" == *"$suffix" ]]; then
    candidate="${laz_stem%"$suffix"}"
    if [[ "$suffix" == _* ]]; then candidate="${candidate%_}"; fi
    candidate="${candidate}.shp"
    if [[ "$candidate" != "${laz_stem}.shp" && "$candidate" != "${site_id}.shp" ]]; then candidates+=("$candidate"); fi
  fi
  for candidate in "${candidates[@]}"; do
    if resolved="$(wildcard_find_exact_polygon "$candidate")"; then
      echo "Polygon match candidate: $candidate" >&2
      printf '%s' "$resolved"; return 0
    else
      rc=$?
      [[ "$rc" -eq 3 ]] && return 3
    fi
  done
  echo "WARNING: No polygon for LAZ stem '$laz_stem'; tried ${candidates[*]}" >&2
  return 1
}

wildcard_fetch_polygon() {
  local s3_shp="$1" local_dir="$2" stem remote_base
  stem="${s3_shp%.*}"
  remote_base="$stem"
  # Site-specific local folder avoids stale .prj and cross-site basename conflicts.
  rm -rf -- "$local_dir"
  mkdir -p -- "$local_dir"
  s5 cp "${remote_base}.*" "${local_dir}/" >&2 || return 1
  local expected="$local_dir/${s3_shp##*/}"
  if [[ ! -s "$expected" ]]; then echo "ERROR: Downloaded .shp missing: $expected" >&2; return 1; fi
  local root="${expected%.*}"
  if [[ ! -s "${root}.shx" || ! -s "${root}.dbf" ]]; then
    echo "ERROR: Polygon requires .shp, .shx and .dbf; incomplete set: $root" >&2
    return 1
  fi
  printf '%s' "$expected"
}
