# Google Colab CLI: A100 Provisioning Workaround

## The Issue
Running `colab new --gpu A100` locally can consistently fail with an HTTP `503 Service Unavailable` error (`"capacity for this runtime may be temporarily unavailable; wait and retry"`), even when your account can allocate an A100 immediately in the Colab web UI.

This is a known backend assignment issue specific to the CLI client (`googlecolab/google-colab-cli` issues #273, #282, #292) where `POST /tun/m/assign` times out after ~30 seconds.

---

## Workaround: Provision in Web UI & Register Locally

`colab exec` only recognizes sessions stored in `~/.config/colab-cli/sessions.json`. Runtimes created in the browser appear in `colab sessions` with a `[?]` prefix because they have no local entry. You can bridge this gap by fetching the backend proxy details via the `colab_cli` Python library and registering the session locally.

### 1. Allocate the Runtime & Find the Endpoint ID
1. Open a notebook in the Colab web UI and connect to an **A100** runtime.
2. In your local terminal, list your active backend sessions:
   ```bash
   colab sessions
   ```
3. Copy the endpoint ID listed next to `[?]` (e.g., `gpu-a100-s-usc1b0-2893aem8nfk8y`).

### 2. Register the Session Locally
Run the following snippet, replacing `ENDPOINT` with your endpoint ID and `NAME` with your preferred local session name:

```bash
ENDPOINT="gpu-a100-s-usc1b0-2893aem8nfk8y"
NAME="a100"

"$(head -n1 "$(which colab)" | sed 's/^#!//')" - "$ENDPOINT" "$NAME" <<'EOF'
import sys
from datetime import datetime, timedelta, timezone
from colab_cli.common import State
from colab_cli.state import SessionState

endpoint, name = sys.argv[1], sys.argv[2]

state = State()
match = next(
    (a for a in state.client.list_assignments() if a.endpoint == endpoint),
    None,
)
if not match:
    raise SystemExit(f"Assignment {endpoint} not found on backend.")

info = match.runtime_proxy_info
expires_at = datetime.now(timezone.utc) + timedelta(
    seconds=info.token_expires_in_seconds
)

state.store.add(
    SessionState(
        name=name,
        token=info.token,
        url=info.url,
        endpoint=match.endpoint,
        token_expires_at=expires_at,
        variant=match.variant,
        accelerator=match.accelerator,
        machine_shape=match.machine_shape,
    )
)
print(f"Registered '{name}' -> {match.endpoint}")
EOF
```

### 3. Verify and Run Commands
Check that the session is recognized without the `[?]` prefix:
```bash
colab status -s a100
```

Run commands on the remote VM. Note that `colab exec` sends input to an IPython kernel, so shell commands must be prefixed with `!` (or use `colab ssh`):
```bash
# Via IPython shell escape
colab exec -s a100 <<< '!nvidia-smi --query-gpu=name --format=csv,noheader'

# Via SSH
colab ssh -s a100 -- echo hello world

# Mount Google Drive from the CLI (opens a browser OAuth prompt)
colab drivemount -s a100 /content/drive
```

---

## Session Lifecycle & Caveats

* **Closing the Browser Tab:** Closing the Colab tab does **not** immediately delete the VM. Backend liveness is tracked by kernel activity.
  * **Colab Pro+ / Google AI Ultra:** Officially supports background execution (up to 24 hours).
  * **Colab Pro / Pay As You Go:** Background execution is best-effort (up to 12 hours). For long, critical jobs, leave the tab open or checkpoint to Google Drive.
  * **Idle Timeouts:** Regardless of plan, idle VMs with no executing code will eventually be reclaimed.
* **Token Refresh:** Proxy tokens expire after 1 hour (3,600 seconds). Because `token_expires_at` is stored in `sessions.json`, `colab-cli` should automatically refresh the token from `list_assignments()`. If you encounter auth errors after an hour, re-run the registration script.
* **Separate Kernel State:** Leaving `kernel_id` and `session_id` unset causes the CLI to start its own Jupyter kernel on the VM rather than sharing in-memory variables with the open browser notebook.

---

## Diagnostic Checks (For Standalone `colab new`)

If you want to periodically test whether standalone CLI provisioning is working again:

1. **Update the CLI:**
   ```bash
   colab update --install && colab version
   ```
2. **Clear orphaned sessions:**
   ```bash
   colab sessions
   colab stop -s <SESSION_NAME>
   ```
3. **Check compute units and GPU eligibility:**
   ```bash
   colab usage
   ```
4. **Omit `--high-mem` and inspect debug logs:**
   ```bash
   colab --logtostderr new --gpu A100
   ```
   If `GET /tun/m/assign` returns `200 OK` and `POST /tun/m/assign` fails with `503` at ~30 seconds, the upstream bug is still active.
