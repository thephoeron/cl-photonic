# Threads

Package: `cl-photonic/parallel`, in the system `cl-photonic/parallel`.
Added in 0.6.0.

The system runs the library's long loops on several threads. Every result has
the same bits as on one thread. It is a system of its own because it depends on
[lparallel](https://github.com/sharplispers/lparallel) and bordeaux-threads,
both in Quicklisp, while cl-photonic itself depends on nothing; the package
`cl-photonic` doesn't export its symbols.

```lisp
(ql:quickload "cl-photonic/parallel" :silent t)
```

The examples below also use its package:

```lisp
(use-package '#:cl-photonic/parallel)
```

Loading it changes nothing. Threads are used only inside `with-workers`, and
nothing turns them on for a whole program.

### `with-workers` (*count*) `&body` *body*

Evaluates *body* with the library's long loops running on *count* threads, and
returns its values. *count* is an integer from 1 to 1024; anything else signals
`argument-error`. The best number is that of the machine's cores.

```lisp
(let* ((stream (make-random-stream 1))
       (u (random-unitary 18 :random-state stream)))
  (= (permanent u)
     (with-workers (4) (permanent u))))
; => T
```

The threads start with *body* and have ended when it is left, whichever way:
normally, by `return-from` or by an error. Starting and ending four takes about
half a millisecond, so put `with-workers` around a whole computation, not inside
its loops.

It holds for calls made by the thread that evaluates *body*. A thread your
program starts inside *body* works alone unless it has a `with-workers` of its
own. Inside another `with-workers`, the inner one's threads are used, and with a
*count* of 1 none are.

### `call-with-workers` *count* *function*

Calls *function*, of no arguments, as the body of `with-workers`, and returns its
values.

### `worker-count`

The number of workers that the library's loops can use here: 1 outside
`with-workers`.

```lisp
(list (worker-count) (with-workers (3) (worker-count)))  ; => (1 3)
```

## Which loops

| Computation | What is done at the same time |
|---|---|
| [Permanents](permanents.md), [hafnians](hafnians.md), one outcome of [partly distinguishable photons](photons.md) or of a [photon source](sources.md) | The fixed chunks of its one sum |
| Tables: the distributions of the photons, sources and Gaussian layers | The outcomes, or the chunks inside one when the outcomes are fewer |
| Samples of [photons](sampling.md), sources and Gaussian light, and `detect` on a simulated device, from a [random stream](streams.md) | The samples, or the chunks inside one when the samples are fewer than the workers |
| Samples of clicks | The probabilities that sets of modes are dark, which all the samples share |
| [Programming a processor](hardware.md) | The columns of the Jacobian, and the rows of *J*ᵀ*J*; the linear solve stays on one thread |
| [Quantum walks](reports.md) | The points in time |

Everything else runs on the caller's thread: matrix products and
decompositions, meshes, characterisation and reports. Each takes little time
next to the loops above, or is one chain of steps in which each needs the last.

Loops nest, and one level goes to the workers: the outermost loop with a task
for each worker, or else with at least as many tasks as the loops inside it. A
loop with less work than about 2¹⁸ steps stays on the caller's thread. That is
0.3 to 0.5 ms on SBCL, about a permanent of 16 photons, and near the size where
four workers began to gain when they were always used.

## Why the bits are the same

Floating-point addition isn't associative, so a sum split differently has other
last digits. Here no split depends on the number of workers:

- **Sums.** A kernel adds its terms in chunks whose size is fixed by the problem,
  and the chunks along the binary tree that halves their range
  ([permanents](permanents.md#arithmetic-scaling-and-chunks)). Cut that tree
  anywhere: take any set of its nodes that every path from the root to a leaf
  meets once. The sum at such a node is a fixed expression in the chunks below
  it, so it has one value, whichever thread computes it and whenever. The
  additions above the cut then have the same operands in the same places as when
  one thread walks the whole tree. Nothing is regrouped, so no rounding changes.
  Where the tree is cut may depend on anything.
- **Loops without a sum.** Each task's result goes to the place of its number,
  and depends only on that number and on data that no task changes. An entry of
  *J*ᵀ*J* is one whole sum over the residuals: splitting it into tiles, as is
  common, would regroup it, so the rows are shared out instead.
- **Samples.** Sample *i* draws from substream *i* of the
  [random stream](streams.md), whichever thread draws it.

This needs every thread to round the same way, and it holds on one Lisp and one
machine type, as the library's [promise](../README.md#limits) does for one
thread.

## Random numbers

Give the samplers a random stream. A `random-state` or a `:uniform` function is
one sequence that the samples take from in turn, so with those the samples stay
on the caller's thread, in order, and draw the same numbers as ever. The sums
inside each sample still use the workers. Samples of clicks draw all their
numbers first, so they gain the same with either.

```lisp
(let* ((stream (make-random-stream 7))
       (u (random-unitary 6 :random-state stream)))
  (flet ((samples () (boson-samples u '(1 1 1 0 0 0) 4 :random-state (substream stream 1))))
    (list (samples) (equal (samples) (with-workers (2) (samples))))))
; => (((1 0 0 1 1 0) (1 1 0 0 1 0) (0 0 0 0 3 0) (0 0 0 2 0 1)) T)
```

## Errors, variables and float modes

- **Errors.** The caller gets the error that one thread would have met first,
  signalled in the caller's own thread, whatever the timing: a task is skipped
  only when one with a lower number has failed. Handlers around the call see it
  as usual. No error reaches lparallel or the debugger of a worker. Restarts
  set up inside a task are gone by then.
- **Variables.** The workers see the caller's bindings of the library's own
  variables, such as `*photon-limit*`. They don't see others you bind.
- **Float modes.** Standard Common Lisp has no word for rounding modes or
  floating-point traps, and the workers get their Lisp's defaults for a new
  thread. If your program changes the rounding mode of its own thread, don't
  expect the same bits.
- **Interrupts.** If you interrupt a computation, the tasks under way finish
  before `with-workers` is left, and the others are skipped. This path has no
  test.

## Where it runs

Two versions of lparallel are about, both numbered 2.8.4: the release in
Quicklisp, of 2016, and its later sources, on GitHub and in Ultralisp, which make
their threads by the second of bordeaux-threads' two APIs. The suite passes with
these:

| Lisp | The release | The later sources (commit 0cb11aa) |
|---|---|---|
| SBCL, Clozure CL, ECL | Yes, in CI | Yes, in CI |
| Clasp 3.0.1-432 | Yes, in CI | No: they can hang, a fault of Clasp's (below) |
| ABCL | Yes, in CI | No: atomics, which they need, doesn't support ABCL |
| LispWorks 8.1.2 for Windows | Not run | Yes, run by hand on 2026-12-23 |
| CLISP (Ubuntu's package) | No threads: built without them | The same |
| CMUCL 21f | No threads: bordeaux-threads 0.9.4 doesn't compile there | The same |

With the later sources, CI leaves out the docstrings of atomics, which need another
library.

Where there are no threads, the system loads without lparallel, and `with-workers` with
two workers or more signals the warning
[`method-substituted`](conditions.md#method-substituted) and evaluates its body
on one thread. The results are the same.

ECL 21.2.1 crashed in 8 of 1110 fresh starts when the first workers of all started
together; the cause isn't known. So there the first `with-workers` starts and ends
one worker by itself before its own, and 1900 fresh starts then had no crash.

On Clasp, use the release of lparallel. The later sources count waiting workers by
compare-and-swap on a vector's element, and in Clasp 3.0.1-432 that loses updates:
four threads adding 1 to an element 500,000 times each gave about 1,860,000 in place
of 2,000,000, without any library. That would explain what was seen: one worker is
left asleep while none is counted, and ending it never returns. The suite hung in
both of its CI runs, and lparallel alone here in five tries of five, at the latest
after 1,181 kernels.

Clasp also keeps the memory of a thread that is joined after it has ended, as most
workers are. With the release of lparallel a session here stopped after about 8,170
uses of `with-workers` with four workers, at Linux's limit of 65,530 memory maps.
One `with-workers` around all the work avoids that.

### LispWorks

LispWorks isn't in CI. On 2026-12-23 both suites of 0.6.0 were run by hand on LispWorks 8.1.2
for Windows and passed: 293 of the library's 293 tests, and 13 of 13 here. lparallel's
later sources of 2026-04-26 and bordeaux-threads 0.9.4 of 2026-10-27 came from
Ultralisp. What changed in 0.6.0 after that run is code for ECL and Clozure CL only.
0.7.0, with its three new layers, hasn't been run there yet.

LispWorks makes a thread only once its multiprocessing has started, and neither
a `-build` script nor the prompt used there had started it. `with-workers` with
two workers or more then signals LispWorks's own error, `Cannot create processes
before multiprocessing is initialized`.

By its manual ([User Guide 19.2.3](https://www.lispworks.com/documentation/lw81/lw/lw-multiprocessing-ug-2.htm)),
the IDE starts multiprocessing itself. At a console, start LispWorks with
`-multiprocessing`; in a script, do the work in a function and have LispWorks
call it:

```
(mp:initialize-multiprocessing "my work" '() 'my-function)
```

That call returns only when multiprocessing has ended, so let the function end
with `(lispworks:quit)` in a script that should end by itself.

To run both suites there, from the repository root,

```
lw81.exe -build tests/tools/threads.lisp
```

starts multiprocessing where it isn't running, writes the report to `threads.log`
and quits. Loading the file does the same at a prompt; it leaves LispWorks open
only where multiprocessing was already running, as in the IDE.

## Times

`tests/tools/workers.lisp` prints this table and checks every result bit for bit
against one thread. The times are the fastest of three calls on SBCL 2.6.11 on a
shared machine with four virtual cores (Intel Xeon, 2.3 GHz), 2026-12-23. From
one run to the next they moved by up to a third.

| Loop | One thread (s) | 2 workers (s) | Gain | 4 workers (s) | Gain |
|---|---|---|---|---|---|
| Permanent, 25 photons | 0.716 | 0.376 | 1.9 | 0.252 | 2.8 |
| One outcome, 13 photons of overlap 1/2 | 0.224 | 0.128 | 1.7 | 0.088 | 2.5 |
| Hafnian, 26 indices | 0.704 | 0.336 | 2.1 | 0.172 | 4.1 |
| Table of outcomes, 7 photons in 12 modes | 0.440 | 0.244 | 1.8 | 0.164 | 2.7 |
| One sample, 21 photons in 42 modes | 0.540 | 0.296 | 1.8 | 0.164 | 3.3 |
| 1000 samples, 11 photons in 22 modes | 0.384 | 0.212 | 1.8 | 0.112 | 3.4 |
| 100 samples of clicks, 13 modes | 0.740 | 0.476 | 1.6 | 0.320 | 2.3 |
| Programming, one step, 20 modes | 0.272 | 0.172 | 1.6 | 0.144 | 1.9 |

Expect less elsewhere. On GitHub's machines, at smaller sizes, four workers made
these loops 1.3 to 2.3 times faster on Clozure CL, 1.5 to 1.9 times on ECL, and up
to 2.1 times on SBCL, where a table that takes a millisecond got slower. CI prints
its table in the summary of each run.

What holds a gain back in a programming step is the linear solve, which stays on
one thread. For the other loops it is probably a slow core among the four at the
end of a loop and, on SBCL, garbage collection, which stops every thread; neither
was measured. More than four cores were never tried.

## How it is built

The core hands each loop to an internal layer, `cl-photonic/tasks`
(`src/tasks.lisp`), as a function of a task's number. Without a runner it calls
the function for each number in turn, and starts no thread. `with-workers` binds
a runner that puts blocks of numbers on an lparallel kernel of its own, and leaves
lparallel's `*kernel*` alone. lparallel only runs closures and says when each is
done, so nothing depends on how it schedules. This follows the map and reduce
patterns that the [roadmap](../ROADMAP.md#optimization-path-040-and-060) planned.

## How it is tested

- The suite `tasks`, 10 tests in the library's own suite, needs no thread. A
  runner there does the tasks of every loop one by one in a random order, and
  the results must have the same bits as in the usual order. A loop that reads
  what another task wrote fails that on every Lisp, and its seed replays it.
- The suite of `cl-photonic/parallel`, 13 tests, 4 of them on Lisps without
  threads, compares every loop with 2, 3, 4 and 7 workers, bit for bit, with one
  thread, and checks errors, variables, and that the threads end. No test there
  passes or fails by how long something takes.
- Under sb-cover every branch of `src/tasks.lisp` and of the two files of
  `parallel/` is taken. Each of the 25 deliberate breaks of the two layers and of
  the loops they run in `tests/tools/deliberate-breaks.lisp` is caught.
- The rest of the library's suite also passes on SBCL when every test runs inside
  `with-workers` and every loop, however small, goes to the threads. That run was
  made once, for 0.6.0; CI doesn't repeat it.

```lisp
(ql:quickload "cl-photonic/parallel-tests" :silent t)
```

then `(asdf:test-system "cl-photonic/parallel")` runs the second. CI runs both on
all seven Lisps.

## Sources

- [lparallel](https://github.com/sharplispers/lparallel) (BSD 3-clause), version
  2.8.4 as in Quicklisp, whose archive is dated 2016-08-25. Its repository has
  changed since under the same version number; commit 0cb11aa of 2026-04-26 was
  tested too. It also needs [atomics](https://shinmera.com/docs/atomics/) and
  trivial-cltl2. The parts used are `make-kernel`, `end-kernel`, `make-channel`,
  `submit-task`, `receive-result` and `*kernel*`.
- [bordeaux-threads](https://github.com/sionescu/bordeaux-threads) (MIT), 0.9.4 as in
  Quicklisp. A version with both APIs, `bordeaux-threads` and
  `bordeaux-threads-2`, is needed.
- McCool, Reinders and Robison, *Structured Parallel Programming* (Morgan
  Kaufmann, 2012): the names of the patterns, from its table of contents. The
  text was not read.

See also: [the documentation index](README.md), [random streams](streams.md) and
[permanents](permanents.md).
