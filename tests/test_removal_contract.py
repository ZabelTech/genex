"""RMAP reference model. No application calls, real job files or deletion.

Each transition denotes a durability boundary, not a way to implement a
filesystem transaction. The model assumes a single writer, trusted enrollment,
unique reservation IDs and independently protected history freshness. It says
nothing about erasing backups, delivered bytes or an operator with raw access.
"""
import hashlib
import json
import os
import tempfile
import unittest
from pathlib import Path
from typing import NamedTuple


class Job(NamedTuple):
    name: str
    reservation: str  # stable from intake through all later publications
    publication: str | None


A = Job("alpha", "a", "published-a")
B = Job("beta", "b", "published-b")
C = Job("gamma", "c", "published-c")


class Snapshot(NamedTuple):
    jobs: tuple[Job, ...]
    selected: str | None
    generation: int = 1
    lineage: str = "fixture"


class Confirmation(NamedTuple):
    operation: str
    snapshot: Snapshot
    epoch: int
    targets: frozenset[str]


class Journal(NamedTuple):
    lineage: str = "fixture"
    epoch: int = 0
    completed: tuple[Confirmation, ...] = ()
    pending: Confirmation | None = None

    def blocked(self):
        records = self.completed + ((self.pending,) if self.pending else ())
        return frozenset().union(*(entry.targets for entry in records))

    def admits(self, snapshot, submission_epoch):
        blocked = self.blocked()
        return (self.lineage == snapshot.lineage and self.pending is None
                and self.epoch == submission_epoch
                and not any(job.reservation in blocked for job in snapshot.jobs))


def confirm(snapshot, history, operation, *, prune=None):
    """Server-issued, opaque in the UI. Only maintenance can select a subset."""
    members = frozenset(job.reservation for job in snapshot.jobs)
    targets = members if prune is None else frozenset(prune)
    if not targets <= members or not history.admits(snapshot, history.epoch):
        raise ValueError("unavailable")
    return Confirmation(operation, snapshot, history.epoch, targets)


def begin(snapshot, history, ticket, *, busy=False):
    """Return a refusal, the original receipt count, or a fenced intent."""
    if ticket is None or snapshot.lineage != history.lineage:
        return "refused", history
    for done in history.completed:
        if done.operation == ticket.operation:
            return (len(done.targets) if done == ticket else "conflict"), history
    if busy:
        return "busy", history
    if history.pending:
        return ("resume" if ticket == history.pending else "pending"), history
    if ticket.snapshot != snapshot or ticket.epoch != history.epoch:
        return "stale", history
    return "started", history._replace(epoch=history.epoch + 1, pending=ticket)


def reconcile(snapshot, history):
    """State after verified removal on a working copy, before acknowledgment."""
    if history.lineage != snapshot.lineage:
        raise ValueError("unrelated volume")
    blocked = history.blocked()
    kept = tuple(job for job in snapshot.jobs if job.reservation not in blocked)
    if snapshot.selected in blocked:
        snapshot = snapshot._replace(selected=None, generation=snapshot.generation + 1)
    return snapshot._replace(jobs=kept)


def finish(snapshot, history):
    if not history.pending or reconcile(snapshot, history) != snapshot:
        raise ValueError("incomplete")
    return history._replace(completed=history.completed + (history.pending,), pending=None)


class Handoff(NamedTuple):
    boot: str
    epoch: int
    drained: bool = False

    def permits(self, *, boot, history, aware):
        """The supervisor controls the mount even when a binary is unaware."""
        return (aware and self.drained and self.boot == boot
                and self.epoch == history.epoch and history.pending is None)


class ConfirmationTests(unittest.TestCase):
    def setUp(self):
        self.live = Snapshot((A,), "a")
        self.history = Journal()
        self.ticket = confirm(self.live, self.history, "first")

    def test_selection_alone_cannot_cover_intake_or_inactive_result(self):
        for jobs in ((A, B._replace(publication=None)), (A, B),
                     (A._replace(publication="new"),), (Job("alpha", "new", None),), ()):
            with self.subTest(jobs=jobs):
                changed = self.live._replace(jobs=jobs)
                self.assertEqual(changed.selected, self.live.selected)
                self.assertEqual(begin(changed, self.history, self.ticket), ("stale", self.history))
        changed = self.live._replace(generation=2)
        self.assertEqual(begin(changed, self.history, self.ticket), ("stale", self.history))

    def test_missing_and_busy_leave_the_original_confirmation_valid(self):
        self.assertEqual(begin(self.live, self.history, None), ("refused", self.history))
        self.assertEqual(begin(self.live, self.history, self.ticket, busy=True),
                         ("busy", self.history))
        outcome, journal = begin(self.live, self.history, self.ticket)
        self.assertEqual(outcome, "started")
        cleared = reconcile(self.live, journal)
        self.assertEqual(cleared, Snapshot((), None, 2))
        done = finish(cleared, journal)
        self.assertEqual(begin(cleared, done, self.ticket), (1, done))

    def test_empty_scope_retry_is_bound_even_if_a_later_job_arrives(self):
        empty = Snapshot((), None)
        ticket = confirm(empty, self.history, "empty")
        _, pending = begin(empty, self.history, ticket)
        done = finish(empty, pending)
        self.assertEqual(begin(self.live, done, ticket), (0, done))
        self.assertEqual(reconcile(self.live, done), self.live)

    def test_two_tabs_lost_reply_and_delayed_submission(self):
        other = confirm(self.live, self.history, "other")
        _, pending = begin(self.live, self.history, self.ticket)
        self.assertEqual(begin(self.live, pending, other), ("pending", pending))
        self.assertFalse(pending.admits(self.live, pending.epoch))
        cleared = reconcile(self.live, pending)
        done = finish(cleared, pending)
        self.assertFalse(done.admits(cleared, self.history.epoch))
        self.assertTrue(done.admits(cleared, done.epoch))
        later = Snapshot((C, Job("alpha", "d", "published-d")), "c", 3)
        self.assertEqual(begin(later, done, self.ticket), (1, done))
        self.assertEqual(begin(later, done, other), ("stale", done))
        reused = confirm(later, done, "first")
        self.assertEqual(begin(later, done, reused), ("conflict", done))
        self.assertEqual(reconcile(later, done), later)

    def test_handoff_excludes_legacy_and_requires_a_fresh_drain_after_restart(self):
        started = Handoff("boot1", self.history.epoch)
        ready = started._replace(drained=True)
        for handoff, boot, aware, allowed in (
                (started, "boot1", True, False), (ready, "boot1", False, False),
                (ready, "boot1", True, True), (ready, "boot2", True, False)):
            with self.subTest(handoff=handoff, boot=boot, aware=aware):
                self.assertEqual(handoff.permits(boot=boot, history=self.history, aware=aware),
                                 allowed)
        _, pending = begin(self.live, self.history, self.ticket)
        done = finish(reconcile(self.live, pending), pending)
        self.assertFalse(ready.permits(boot="boot1", history=done, aware=True))
        again = Handoff("boot2", done.epoch, drained=True)
        self.assertFalse(again.permits(boot="boot2", history=pending, aware=True))
        self.assertTrue(again.permits(boot="boot2", history=done, aware=True))

    def test_partial_removal_resumes_only_original_intent(self):
        live = Snapshot((A, B), "b")
        ticket = confirm(live, self.history, "all")
        _, pending = begin(live, self.history, ticket)
        for interrupted in (live, Snapshot((A, B), None, 2), Snapshot((B,), None, 2)):
            with self.subTest(interrupted=interrupted):
                with self.assertRaisesRegex(ValueError, "incomplete"):
                    finish(interrupted, pending)
                self.assertEqual(begin(interrupted, pending, ticket), ("resume", pending))
                cleared = reconcile(interrupted, pending)
                self.assertEqual(cleared, Snapshot((), None, 2))
                done = finish(cleared, pending)
                self.assertEqual(begin(cleared, done, ticket), (2, done))


def encode(value):
    return json.dumps(value, default=sorted, separators=(",", ":")).encode()


def restore(image, record, trusted_head):
    """Read inert fixtures. The independent head binds lineage AND exact bytes."""
    if not record.exists() or trusted_head is None:
        raise ValueError("unverified")
    raw = record.read_bytes()
    if hashlib.sha256(raw).digest() != trusted_head:
        raise ValueError("unverified")
    lineage, _, complete, pending = json.loads(raw)
    jobs, _, _, volume = json.loads(image.read_bytes())
    # Only the reservation sets affect visibility on a reconciled clone.
    records = complete + ([pending] if pending else [])
    blocked = {key for _, _, _, targets in records for key in targets}
    if lineage != volume:
        raise ValueError("unrelated volume")
    return tuple(Job(*job) for job in jobs if job[1] not in blocked)


class RestoreTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        # A separate filesystem where available. tmpfs models separation only.
        shm = Path("/dev/shm")
        location = shm if shm.is_dir() and os.access(shm, os.W_OK | os.X_OK) else None
        external = Path(self.enterContext(tempfile.TemporaryDirectory(dir=location)))
        self.record = external / "journal"
        self.before = root / "a"
        self.before.write_bytes(encode(Snapshot((A,), "a")))
        self.both = root / "ab"
        self.live = Snapshot((A, B), "b")
        self.both.write_bytes(encode(self.live))
        self.healthy = Journal()
        prune = confirm(self.live, self.healthy, "prune-a", prune={"a"})
        _, self.intent = begin(self.live, self.healthy, prune)
        self.done = finish(reconcile(self.live, self.intent), self.intent)

    def retain(self, history):
        raw = encode(history)
        self.record.write_bytes(raw)
        return hashlib.sha256(raw).digest()

    def test_identical_snapshots_require_different_restore_decisions(self):
        for image, initial, allowed in ((self.before, (A,), ()), (self.both, (A, B), (B,))):
            original = image.read_bytes()
            for history, expected in ((self.healthy, initial), (self.intent, allowed),
                                      (self.done, allowed)):
                with self.subTest(image=image.name, epoch=history.epoch, pending=bool(history.pending)):
                    head = self.retain(history)
                    self.assertEqual(restore(image, self.record, head), expected)
                    self.assertEqual(image.read_bytes(), original)
        # A pre-publication copy of a removed job shares its reservation identity.
        older = Snapshot((A._replace(publication=None), B), "b")
        self.assertEqual(reconcile(older, self.done), Snapshot((B,), "b"))
        self.assertFalse(self.done.admits(older, self.done.epoch))
        self.assertTrue(self.done.admits(reconcile(older, self.done), self.done.epoch))

    def test_repeated_restore_retains_both_removals_and_neighbor(self):
        later = Snapshot((B, C), "c", 3)
        third = self.before.with_name("bc")
        third.write_bytes(encode(later))
        prune = confirm(later, self.done, "prune-c", prune={"c"})
        _, intent = begin(later, self.done, prune)
        working = reconcile(later, intent)
        self.assertEqual(working, Snapshot((B,), None, 4))
        head = self.retain(finish(working, intent))
        for image in (third, self.both, self.before, third, self.both):
            self.assertEqual(restore(image, self.record, head), () if image == self.before else (B,))

    def test_history_gap_stops_before_serving_even_the_neighbor(self):
        head = self.retain(self.done)
        with self.assertRaisesRegex(ValueError, "unverified"):
            restore(self.both, self.record, None)
        for bad in (None, b"broken", encode(self.healthy), encode(self.intent)):
            if bad is None:
                self.record.unlink()
            else:
                self.record.write_bytes(bad)
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "unverified"):
                restore(self.both, self.record, head)
        other = self.retain(Journal(lineage="other"))
        with self.assertRaisesRegex(ValueError, "unrelated"):
            restore(self.both, self.record, other)
        self.retain(self.done)
        self.assertEqual(restore(self.both, self.record, head), (B,))
