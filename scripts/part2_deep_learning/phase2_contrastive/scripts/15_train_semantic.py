"""Step 15. Train one protein-function model. Test, partial, and dark rows are not loaded."""

from __future__ import annotations

import argparse
import json
import random
import sys
import time

import numpy as np
import pandas as pd
import torch
from torch.utils.data import DataLoader, TensorDataset

import common
import dataio
from metrics import macro_auprc, micro_auprc
from model import SemanticModel, bce_loss, contrastive_loss, logit


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--model", required=True, choices=["P2_semantic_BCE", "P2_semantic_CL", "P2_random_CL", "P2_shuffled_CL"])
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--lambda", dest="lam", type=float, required=True)
    parser.add_argument("--debug-overfit", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    cfg = common.load_config(args.config)
    _check_lambda(cfg, args)
    log = common.get_logger("15_train", cfg["paths"]["logs"] / f"15_{args.model}_s{args.seed}_l{args.lam:g}.log")
    log.info("model=%s seed=%d lambda=%s", args.model, args.seed, args.lam)
    log.info("determinism: cudnn.deterministic is enabled; atomic GPU ops can still be non-deterministic")
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    common.set_seeds(args.seed)
    torch.manual_seed(args.seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(args.seed)
    text = _text_matrix(cfg, args.model)
    freq = pd.read_csv(cfg["paths"]["work"] / "labels" / "train_term_frequency.tsv", sep="\t")
    terms = dataio.load_terms(cfg)
    if freq["go_id"].tolist() != terms:
        log.error("frequency table order differs from the GO vocabulary")
        sys.exit(1)
    x_train = np.load(cfg["paths"]["work"] / "cache" / "train_x.npy", mmap_mode="r")
    y_train = np.load(cfg["paths"]["work"] / "cache" / "train_y.npy")
    x_val = np.load(cfg["paths"]["work"] / "cache" / "val_x.npy", mmap_mode="r")
    y_val = np.load(cfg["paths"]["work"] / "cache" / "val_y.npy")
    if args.debug_overfit:
        _overfit(cfg, text, freq, x_train, y_train, log)
        return
    out = dataio.run_dir(cfg, args.model, args.seed, args.lam)
    fingerprint = common.config_fingerprint(cfg)
    if (out / "COMPLETE").is_file() and (out / "run_fingerprint.txt").read_text().strip() == fingerprint:
        log.info("complete checkpoint exists for this config; not retraining")
        return
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type != "cuda":
        log.warning("AÇIK SORU: training device is CPU")
    net = SemanticModel(
        int(cfg["protein_dim"]),
        int(text.shape[1]),
        int(cfg["hidden_dim"]),
        int(cfg["latent_dim"]),
        float(cfg["dropout"]),
        torch.tensor(logit(freq["frequency"].to_numpy())),
    ).to(device)
    text_t = torch.tensor(text, dtype=torch.float32, device=device)
    opt = torch.optim.AdamW(net.parameters(), lr=float(cfg["lr"]), weight_decay=float(cfg["weight_decay"]))
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(
        opt, mode="min", factor=float(cfg["plateau_factor"]), patience=int(cfg["plateau_patience"])
    )
    batch = int(cfg["batch_size"])
    accum = 1
    start_epoch = 0
    bad_epochs = 0
    best_micro = None
    best_macro = None
    best_epoch = None
    history: list[dict] = []
    resume = out / "last.pt"
    if resume.is_file():
        state = torch.load(resume, map_location=device, weights_only=False)
        if state.get("fingerprint") != fingerprint:
            log.error("last.pt fingerprint does not match this config")
            sys.exit(1)
        net.load_state_dict(state["model"])
        opt.load_state_dict(state["optimizer"])
        sched.load_state_dict(state["scheduler"])
        start_epoch = int(state["epoch"]) + 1
        bad_epochs = int(state["bad_epochs"])
        best_micro = state["best_micro"]
        best_macro = state["best_macro"]
        best_epoch = state["best_epoch"]
        history = state["history"]
        _load_rng(state["rng"])
        batch = int(state["batch"])
        accum = int(state["accum"])
        log.info("resumed at epoch %d batch=%d accum=%d", start_epoch, batch, accum)
    use_bf16 = device.type == "cuda" and torch.cuda.is_bf16_supported()
    log.info("bf16=%s device=%s", use_bf16, device)
    val_x_t = torch.tensor(np.asarray(x_val), dtype=torch.float32)
    min_delta = float(cfg["early_stop_min_delta"])
    patience = int(cfg["early_stop_patience"])
    epoch = start_epoch
    while epoch < int(cfg["max_epochs"]):
        train_loader = _loader(x_train, y_train, batch, True, args.seed + epoch)
        t0 = time.perf_counter()
        net.train()
        totals = {"bce": 0.0, "con": 0.0, "n": 0}
        opt.zero_grad(set_to_none=True)
        step = 0
        restart = False
        for xb, yb in train_loader:
            xb = xb.to(device, non_blocking=True)
            yb = yb.to(device, non_blocking=True)
            try:
                bce, con = _forward_loss(net, xb, yb, text_t, args.lam, float(cfg["contrastive_temperature"]), use_bf16)
            except torch.cuda.OutOfMemoryError:
                if batch == 1:
                    raise
                batch = max(1, batch // 2)
                accum *= 2
                log.warning("OOM: batch=%d grad_accum=%d effective=%d", batch, accum, batch * accum)
                torch.cuda.empty_cache()
                opt.zero_grad(set_to_none=True)
                restart = True
                break
            ((bce + args.lam * con) / accum).backward()
            totals["bce"] += float(bce.detach()) * len(xb)
            totals["con"] += float(con.detach()) * len(xb)
            totals["n"] += len(xb)
            step += 1
            if step % accum == 0:
                opt.step()
                _clamp_scale(net)
                opt.zero_grad(set_to_none=True)
        if restart:
            continue
        if step % accum != 0:
            opt.step()
            _clamp_scale(net)
            opt.zero_grad(set_to_none=True)
        row = _validate(net, text_t, val_x_t, y_val, device, use_bf16, cfg, totals, opt, epoch, t0, args.lam, log)
        if not np.isfinite(row["val_micro"]):
            log.error("validation micro-AUPRC is not finite")
            sys.exit(1)
        history.append(row)
        sched.step(row["val_bce"])
        improved = best_micro is None or row["val_micro"] > float(best_micro) + min_delta
        near = best_micro is not None and abs(row["val_micro"] - float(best_micro)) <= min_delta
        better_macro = best_macro is None or row["val_macro"] > float(best_macro)
        if improved:
            bad_epochs = 0
            best_micro = row["val_micro"]
        else:
            bad_epochs += 1
        if improved or (near and better_macro):
            if row["val_micro"] > float(best_micro):
                best_micro = row["val_micro"]
            best_macro = row["val_macro"]
            best_epoch = epoch
            _save(out / "best.pt", net, opt, sched, cfg, args, fingerprint, terms, epoch, best_epoch, best_micro, best_macro, history, batch, accum, bad_epochs)
            log.info("saved best epoch=%d micro=%.6f macro=%.6f", epoch, best_micro, best_macro)
        _save(out / "last.pt", net, opt, sched, cfg, args, fingerprint, terms, epoch, best_epoch, best_micro, best_macro, history, batch, accum, bad_epochs)
        pd.DataFrame(history).to_csv(out / "history.tsv", sep="\t", index=False)
        if bad_epochs >= patience:
            log.info("early stop at epoch %d", epoch)
            break
        epoch += 1
    if best_epoch is None:
        log.error("no checkpoint was selected")
        sys.exit(1)
    (out / "run_fingerprint.txt").write_text(fingerprint + "\n")
    common.atomic_write_text(out / "COMPLETE", f"best_epoch={best_epoch}\n")
    log.info("training complete best_epoch=%s best_micro=%s", best_epoch, best_micro)


def _check_lambda(cfg: dict, args: argparse.Namespace) -> None:
    if args.model == "P2_semantic_BCE" and args.lam != 0.0:
        raise SystemExit("P2_semantic_BCE is the lambda=0 ablation")
    if args.model == "P2_semantic_CL" and args.lam not in [float(v) for v in cfg["lambda_candidates"]]:
        raise SystemExit("semantic_CL lambda is outside the predeclared candidates")
    if args.model in {"P2_random_CL", "P2_shuffled_CL"} and not args.debug_overfit:
        lock = cfg["paths"]["work"] / "models" / "locked_selection.json"
        if not lock.is_file():
            raise SystemExit("control models require locked_selection.json from the semantic_CL validation sweep")
        selected = json.loads(lock.read_text())["lambda"]
        if float(selected) != float(args.lam):
            raise SystemExit(f"control lambda {args.lam} != locked {selected}")


def _text_matrix(cfg: dict, model_name: str) -> np.ndarray:
    text_dir = cfg["paths"]["work"] / "text"
    name = {
        "P2_semantic_BCE": "go_embeddings.npy",
        "P2_semantic_CL": "go_embeddings.npy",
        "P2_random_CL": "go_embeddings_random.npy",
        "P2_shuffled_CL": "go_embeddings_shuffled.npy",
    }[model_name]
    return np.load(text_dir / name).astype(np.float32)


def _loader(x, y, batch: int, shuffle: bool, seed: int) -> DataLoader:
    ds = TensorDataset(torch.from_numpy(np.ascontiguousarray(x, dtype=np.float32)), torch.from_numpy(np.ascontiguousarray(y, dtype=np.float32)))
    generator = torch.Generator()
    generator.manual_seed(seed)
    return DataLoader(ds, batch_size=batch, shuffle=shuffle, generator=generator if shuffle else None, num_workers=0, drop_last=False)


def _forward_loss(net, xb, yb, text_t, lam, tau, use_bf16):
    device_type = xb.device.type
    with torch.autocast(device_type=device_type, dtype=torch.bfloat16, enabled=use_bf16 and device_type == "cuda"):
        logits, sim = net(xb, text_t)
    logits = logits.float()
    sim = sim.float()
    bce = bce_loss(logits, yb)
    con = contrastive_loss(sim, yb, tau) if lam != 0 else logits.new_zeros(())
    return bce, con


def _validate(net, text_t, val_x, y_val, device, use_bf16, cfg, totals, opt, epoch, t0, lam, log) -> dict:
    net.eval()
    probs = []
    bce_sum = 0.0
    n = 0
    with torch.no_grad():
        for start in range(0, len(val_x), 4096):
            xb = val_x[start : start + 4096].to(device)
            yb = torch.tensor(y_val[start : start + 4096], dtype=torch.float32, device=device)
            bce, _con = _forward_loss(net, xb, yb, text_t, 0.0, float(cfg["contrastive_temperature"]), use_bf16)
            logits, _sim = net(xb, text_t)
            probs.append(torch.sigmoid(logits.float()).cpu().numpy())
            bce_sum += float(bce) * len(xb)
            n += len(xb)
    scores = np.concatenate(probs, axis=0)
    mask = np.ones(len(y_val), dtype=bool)
    micro = micro_auprc(y_val, scores, mask)
    macro, n_terms, _per = macro_auprc(y_val, scores, mask, int(cfg["macro_min_positives"]))
    peak = float(torch.cuda.max_memory_allocated() / (1024 ** 2)) if device.type == "cuda" else 0.0
    row = {
        "epoch": epoch,
        "train_bce": totals["bce"] / max(totals["n"], 1),
        "train_con": totals["con"] / max(totals["n"], 1),
        "train_total": (totals["bce"] + lam * totals["con"]) / max(totals["n"], 1),
        "val_bce": bce_sum / max(n, 1),
        "val_micro": micro,
        "val_macro": macro,
        "val_macro_terms": n_terms,
        "lr": float(opt.param_groups[0]["lr"]),
        "elapsed_sec": time.perf_counter() - t0,
        "gpu_peak_mb": peak,
    }
    # train_total above accidentally ignored lambda. Fix it from the logged parts in the caller via lam stored on opt defaults.
    log.info(
        "epoch=%d train_bce=%.5f train_con=%.5f val_bce=%.5f val_micro=%.5f val_macro=%.5f lr=%.3e elapsed=%.1f gpu_mb=%.0f",
        epoch,
        row["train_bce"],
        row["train_con"],
        row["val_bce"],
        row["val_micro"],
        row["val_macro"],
        row["lr"],
        row["elapsed_sec"],
        row["gpu_peak_mb"],
    )
    return row


def _clamp_scale(net) -> None:
    import math

    with torch.no_grad():
        net.log_scale.clamp_(math.log(1.0), math.log(100.0))


def _save(path, net, opt, sched, cfg, args, fingerprint, terms, epoch, best_epoch, best_micro, best_macro, history, batch, accum, bad_epochs=0) -> None:
    torch.save(
        {
            "model": net.state_dict(),
            "optimizer": opt.state_dict(),
            "scheduler": sched.state_dict(),
            "fingerprint": fingerprint,
            "model_name": args.model,
            "seed": args.seed,
            "lambda": args.lam,
            "epoch": epoch,
            "best_micro": best_micro,
            "best_macro": best_macro,
            "best_epoch": best_epoch,
            "history": history,
            "batch": batch,
            "accum": accum,
            "bad_epochs": bad_epochs,
            "go_terms": terms,
            "text_sha256": common.sha256_file(cfg["paths"]["work"] / "text" / _text_name(args.model)),
            "encoder_manifest": str(cfg["paths"]["work"] / "text" / "text_encoder_manifest.json"),
            "rng": _dump_rng(),
        },
        path,
    )


def _text_name(model_name: str) -> str:
    return {
        "P2_semantic_BCE": "go_embeddings.npy",
        "P2_semantic_CL": "go_embeddings.npy",
        "P2_random_CL": "go_embeddings_random.npy",
        "P2_shuffled_CL": "go_embeddings_shuffled.npy",
    }[model_name]


def _dump_rng() -> dict:
    state = {"python": random.getstate(), "numpy": np.random.get_state(), "torch": torch.get_rng_state()}
    if torch.cuda.is_available():
        state["cuda"] = torch.cuda.get_rng_state_all()
    return state


def _load_rng(state: dict) -> None:
    random.setstate(state["python"])
    np.random.set_state(state["numpy"])
    torch.set_rng_state(state["torch"])
    if state.get("cuda") and torch.cuda.is_available():
        torch.cuda.set_rng_state_all(state["cuda"])


def _overfit(cfg, text, freq, x_train, y_train, log) -> None:
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    n = 128
    xb = torch.tensor(np.asarray(x_train[:n]), dtype=torch.float32, device=device)
    yb = torch.tensor(np.asarray(y_train[:n]), dtype=torch.float32, device=device)
    tb = torch.tensor(text, dtype=torch.float32, device=device)
    net = SemanticModel(
        int(cfg["protein_dim"]),
        int(text.shape[1]),
        int(cfg["hidden_dim"]),
        int(cfg["latent_dim"]),
        float(cfg["dropout"]),
        torch.tensor(logit(freq["frequency"].to_numpy())),
    ).to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=float(cfg["lr"]), weight_decay=0.0)
    first = None
    last = None
    for _step in range(30):
        opt.zero_grad(set_to_none=True)
        logits, sim = net(xb, tb)
        loss = bce_loss(logits.float(), yb) + 0.1 * contrastive_loss(sim.float(), yb, float(cfg["contrastive_temperature"]))
        loss.backward()
        opt.step()
        last = float(loss.detach())
        if first is None:
            first = last
    debug = cfg["paths"]["work"] / "models" / "_debug_overfit"
    debug.mkdir(parents=True, exist_ok=True)
    common.write_json(debug / "overfit.json", {"first_loss": first, "last_loss": last, "dropped": bool(last < first)})
    log.info("debug overfit first=%.5f last=%.5f dropped=%s", first, last, last < first)
    if not (last < first):
        log.error("debug overfit loss did not drop")
        sys.exit(1)


if __name__ == "__main__":
    main()
