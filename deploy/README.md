# Deploying RatGTEx

Run [deploy.sh](deploy.sh) from your local checkout with SSH access to
`root@ratgtex.org`. It syncs the working tree, including uncommitted edits.
Review `git status` and run the [release checks](../README.md#deploying-the-portal)
first. Complete the v5 migration below before routine updates.

## Routine updates

```sh
./deploy/deploy.sh site          # build and preview transfers
./deploy/deploy.sh site --apply  # publish static files

./deploy/deploy.sh api           # preview API changes
./deploy/deploy.sh api --apply   # sync code, restart watcher, check metadata
```

- **Site** builds Rollup and Jekyll locally in a fresh destination. Before
  publishing it checks that nginx serves v5 metadata. It syncs static files
  into `/var/www/ratgtex.org/html/`, skipping data, API and deployment
  directories. Static changes need no service restart.
- **API** copies Python modules, requirements and the prediction inventory
  into `/root/ratgtex-portal/`. It expects a working v5 watcher. If dependencies
  change, stage the files and install them in the service environment first.
  For a coordinated release update the API before the site.
- **stage-api** copies the API plus both config templates to the private
  directory without restarting anything. It writes directly into that
  directory, so use it during maintenance once the API is live.

No target transfers release data, deletes stale remote files, installs
requirements or activates server configuration. Review obsolete files
separately. Keep a backup before changes since updates happen in place.

## First v5 migration

The old `/root/ratgtex` symlink points to the **public web root**. The v4
Circus daemon started in its `api/` directory. A watcher restart alone
keeps that configuration. Preserve the v4 site, data, environment, Circus
and nginx configs for rollback. Schedule the switch together because v4
and v5 use the same port.

1. Transfer and verify the [prepared release](../api/README.md#preparing-v5-on-the-hpc)
   separately. The proposed `RATGTEX_DATA_DIR` is
   `/mnt/blockstorage/ratgtex/data/v5` with `manifest.json` at its root.
   Supply matching Round 11.3 ZIPs in `/mnt/blockstorage/ratgtex-predictions`
   and publish the corresponding prediction downloads under `/data/predict/`.
   Preserve the previous Round 11.2 files for rollback. Check publication
   clearance and grant nginx read access to public files only. Never link
   the whole v5 directory into the web root.
2. Review `./deploy/deploy.sh stage-api`, then run it with `--apply`.
   On the VPS, check [circus.ini](circus.ini) against the actual paths.
   Back up the existing Python environment before installing dependencies.
   From `/root/ratgtex-portal`, run
   `/root/venv/bin/python -m pip install -r requirements.txt` and
   `/root/venv/bin/python -m pip check`. Confirm the service can read the
   release, prediction indexes and `_data/predictions.json`.
3. During cutover, stop the old Circus daemon after checking its watchers.
   Start the replacement from `/root/ratgtex-portal` with
   `/root/venv/bin/circusd deploy/circus.ini --daemon`. Update the boot
   procedure to use that config. Verify the loopback check below.
4. Compare the staged [nginx.conf](nginx.conf) with
   `/etc/nginx/sites-available/ratgtex.org`. It assumes existing Certbot
   certificates. Back up that site file, install the reviewed replacement
   at the same path and run `nginx -t && systemctl reload nginx`. Leave
   the default and TWAS sites alone. On failure restore the backup.
5. Check public metadata, then run the site dry run and apply from the
   local checkout. Verify downloads, the prediction page and an archived
   download. After verification move the obsolete public `api/` tree and
   `requirements.txt` outside the web root. Preserve all existing archives.
   For rollback, restore the saved v4 files, environment, watcher and
   nginx configuration together, test nginx and reload.

## Smoke checks

Run on the VPS. Inspect the metadata for release v5 and confirm both
private paths return 404.

```sh
curl -fsS http://127.0.0.1:8000/api/v5/metadata
curl -fsS https://ratgtex.org/api/v5/metadata
curl -fsSI https://ratgtex.org/data/v5/site/autocomplete.json
curl -fsSI https://ratgtex.org/data/v5/downloads/metadata/rats.v5.tsv
curl -I https://ratgtex.org/data/v5/manifest.json
curl -I https://ratgtex.org/api/app.py
```
