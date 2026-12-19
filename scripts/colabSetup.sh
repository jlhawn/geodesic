#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")/.."

EXPECT_VENDOR=${EXPECT_VENDOR-$([ "$(uname)" = Linux ] && echo nvidia || true)}
ENV_FILE=${ENV_FILE:-/tmp/webgcm-colab.env}
SKIP_GPU_CHECK=${SKIP_GPU_CHECK:-0}
SUDO=; if [ "$(id -u)" -ne 0 ]; then SUDO=sudo; fi

apt_updated=
apt_ready() {
  command -v apt-get > /dev/null || { echo "colabSetup: $1 is missing and apt-get is unavailable" >&2; return 1; }
  [ -n "$apt_updated" ] || { $SUDO apt-get -o DPkg::Lock::Timeout=600 update -qq > /dev/null && apt_updated=1; }
}
apt_install() {
  $SUDO env DEBIAN_FRONTEND=noninteractive NEEDRESTART_MODE=a apt-get -o DPkg::Lock::Timeout=600 install -y -qq --no-install-recommends "$@" > /dev/null
}
node_major() { node -e 'console.log(process.versions.node.split(".")[0])' 2>/dev/null || echo 0; }

if [ "$(node_major)" -lt 22 ]; then
  echo "Installing Node.js 22..."
  apt_ready "node 22"
  command -v curl > /dev/null || apt_install curl ca-certificates gnupg
  curl -fsSL https://deb.nodesource.com/setup_22.x | ${SUDO:+$SUDO -E} bash - > /dev/null
  apt_install nodejs
fi

if ! command -v rsync > /dev/null; then apt_ready rsync && apt_install rsync; fi

if [ "$(uname)" = Linux ]; then
  if ! command -v vulkaninfo > /dev/null || ! ldconfig -p 2>/dev/null | grep -q 'libvulkan\.so\.1'; then
    echo "Installing Vulkan loader and tools..."
    apt_ready "vulkan"
    apt_install libvulkan1 vulkan-tools
  fi
fi

has_nvidia_vulkan() {
  vulkaninfo --summary 2>/dev/null | grep -E 'deviceName|deviceType|driverName' | grep -qi nvidia
}

find_host_nvidia_glx() {
  for dir in /usr/lib64-nvidia /usr/lib/x86_64-linux-gnu /usr/local/nvidia/lib64; do
    if [ -e "$dir/libGLX_nvidia.so.0" ]; then
      echo "$dir/libGLX_nvidia.so.0"
      return 0
    fi
  done
  return 1
}

write_icd() {
  local lib=$1
  $SUDO mkdir -p /etc/vulkan/icd.d
  printf '{\n  "file_format_version": "1.0.0",\n  "ICD": {\n    "library_path": "%s",\n    "api_version": "1.3.0"\n  }\n}\n' "$lib" | $SUDO tee /etc/vulkan/icd.d/nvidia_icd.json > /dev/null
}

extra_ld=
icd_file=
if [ "$(uname)" = Linux ] && [ "$SKIP_GPU_CHECK" != 1 ] && command -v nvidia-smi > /dev/null; then
  driver_full=$(nvidia-smi --query-gpu=driver_version --format=csv,noheader | head -1 | tr -d ' ')
  driver_major=${driver_full%%.*}
  echo "Detected GPU: $(nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader | head -1)"

  if ! has_nvidia_vulkan; then
    if host_glx=$(find_host_nvidia_glx); then
      echo "Wiring host-mounted $host_glx into /etc/vulkan/icd.d/nvidia_icd.json..."
      write_icd "$host_glx"
      host_dir=$(dirname "$host_glx")
      export LD_LIBRARY_PATH="${host_dir}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
      export VK_DRIVER_FILES="/etc/vulkan/icd.d/nvidia_icd.json"
      export VK_ICD_FILENAMES="/etc/vulkan/icd.d/nvidia_icd.json"
      extra_ld=$host_dir
      icd_file="/etc/vulkan/icd.d/nvidia_icd.json"
    fi
  fi

  if ! has_nvidia_vulkan && [ -n "$driver_major" ]; then
    echo "Installing libnvidia-gl-${driver_major} to expose Vulkan on Colab's driver branch ${driver_major}..."
    apt_ready "libnvidia-gl-${driver_major}"
    apt_install "libnvidia-gl-${driver_major}" || apt_install "libnvidia-gl-${driver_major}-server" || true
    if [ -f /usr/share/vulkan/icd.d/nvidia_icd.json ]; then
      icd_file="/usr/share/vulkan/icd.d/nvidia_icd.json"
      export VK_DRIVER_FILES="$icd_file"
      export VK_ICD_FILENAMES="$icd_file"
    elif host_glx=$(find_host_nvidia_glx); then
      write_icd "$host_glx"
      icd_file="/etc/vulkan/icd.d/nvidia_icd.json"
      export VK_DRIVER_FILES="$icd_file"
      export VK_ICD_FILENAMES="$icd_file"
    fi
  fi
fi

if [ -n "$ENV_FILE" ]; then
  mkdir -p "$(dirname "$ENV_FILE")"
  : > "$ENV_FILE"
  if [ -n "$extra_ld" ]; then printf 'export LD_LIBRARY_PATH="%s${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"\n' "$extra_ld" >> "$ENV_FILE"; fi
  if [ -n "$icd_file" ]; then
    printf 'export VK_DRIVER_FILES="%s"\n' "$icd_file" >> "$ENV_FILE"
    printf 'export VK_ICD_FILENAMES="%s"\n' "$icd_file" >> "$ENV_FILE"
  fi
fi

if [ ! -f node_modules/webgpu/package.json ]; then
  echo "Installing npm dependencies (webgpu / Dawn)..."
  npm ci --no-audit --no-fund > /dev/null 2>&1 || {
    apt_ready "build-essential"
    apt_install build-essential python3
    npm ci --no-audit --no-fund > /dev/null
  }
fi

echo "Node: $(node --version), webgpu: $(node -p 'require("./node_modules/webgpu/package.json").version')"
df -h /content 2>/dev/null | tail -1 || df -h . | tail -1

if [ "$SKIP_GPU_CHECK" = 1 ]; then
  echo "GPU check skipped (SKIP_GPU_CHECK=1)."
  exit 0
fi

if command -v vulkaninfo > /dev/null; then
  vulkan_summary=$(vulkaninfo --summary 2>/dev/null | grep -E 'deviceName|deviceType|driverName|apiVersion' || true)
  echo "$vulkan_summary"
  if [ "$EXPECT_VENDOR" = nvidia ] && ! echo "$vulkan_summary" | grep -qi nvidia; then
    echo "ERROR: vulkaninfo found no NVIDIA device (refusing CPU fallback)." >&2
    exit 1
  fi
fi

EXPECT_VENDOR="$EXPECT_VENDOR" node --input-type=module -e '
  const { create, globals } = await import("webgpu");
  Object.assign(globalThis, globals);
  const adapter = await create([]).requestAdapter();
  if (!adapter) { console.error("ERROR: no WebGPU adapter"); process.exit(1); }
  const i = adapter.info ?? {};
  console.log("WebGPU adapter:", [i.vendor, i.architecture, i.device, i.description].filter(Boolean).join(" | "));
  console.log("maxBufferSize:", Math.round((adapter.limits?.maxBufferSize ?? 0) / 1048576), "MiB");
  const want = process.env.EXPECT_VENDOR;
  if (want && !String(i.vendor).toLowerCase().includes(want.toLowerCase())) {
    console.error("ERROR: adapter vendor is not " + want);
    process.exit(1);
  }
  const device = await adapter.requestDevice();
  const buf = device.createBuffer({ size: 16, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC });
  device.queue.writeBuffer(buf, 0, new Float32Array([1, 2, 3, 4]));
  const staging = device.createBuffer({ size: 16, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ });
  const enc = device.createCommandEncoder();
  enc.copyBufferToBuffer(buf, 0, staging, 0, 16);
  device.queue.submit([enc.finish()]);
  await staging.mapAsync(GPUMapMode.READ);
  const out = Array.from(new Float32Array(staging.getMappedRange().slice(0)));
  staging.unmap(); staging.destroy(); buf.destroy(); device.destroy();
  if (out.join(",") !== "1,2,3,4") { console.error("ERROR: buffer round-trip mismatch:", out); process.exit(1); }
  console.log("WebGPU device + buffer round-trip: OK");
  process.exit(0);
'
