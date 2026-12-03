//! Running the jobs of one call on scoped threads.
//!
//! Every threaded operation in the crate cuts its work into numbered jobs and
//! hands them to [`run`], so this is the one place a thread is started.

use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::error::{Error, Result};

/// Refuse a thread count of 0.
pub(crate) fn check(threads: usize) -> Result<()> {
    if threads == 0 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "a thread count of 0 was given, and at least 1 is needed",
        )
        .into());
    }

    Ok(())
}

/// Run `job` for every number below `jobs` on up to `threads` threads, and
/// return the results in job order.
///
/// # Errors
///
/// The error of the lowest-numbered job that failed.
pub(crate) fn run<T, F>(jobs: usize, threads: usize, job: F) -> Result<Vec<T>>
where
    T: Send,
    F: Fn(usize) -> Result<T> + Sync,
{
    let workers = threads.min(jobs);
    if workers <= 1 {
        return (0..jobs).map(job).collect();
    }

    let next = AtomicUsize::new(0);
    let work = || {
        let mut done = Vec::new();
        loop {
            let n = next.fetch_add(1, Ordering::Relaxed);
            if n >= jobs {
                return (done, None);
            }

            match job(n) {
                Ok(result) => done.push((n, result)),
                Err(e) => return (done, Some((n, e))),
            }
        }
    };

    let (outcomes, refused) = std::thread::scope(|scope| {
        let mut spawned = Vec::with_capacity(workers - 1);
        let mut refused = None;

        // the calling thread is one of the workers
        for _ in 1..workers {
            match std::thread::Builder::new().spawn_scoped(scope, work) {
                Ok(handle) => spawned.push(handle),
                Err(e) => {
                    // no job is handed out after this, so the
                    // started workers stop after their current one
                    next.store(jobs, Ordering::Relaxed);
                    refused = Some(e);
                    break;
                }
            }
        }
        let own = if refused.is_none() {
            work()
        } else {
            (Vec::new(), None)
        };

        let outcomes: Vec<_> = std::iter::once(own)
            .chain(spawned.into_iter().map(|handle| {
                handle
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
            }))
            .collect();

        (outcomes, refused)
    });
    if let Some(e) = refused {
        return Err(e.into());
    }

    let mut done = Vec::with_capacity(jobs);
    let mut failed: Option<(usize, Error)> = None;
    for (results, failure) in outcomes {
        done.extend(results);

        // jobs are handed out in order and a worker stops at
        // its first failure, so every job below the lowest
        // failure here ran and succeeded
        if let Some((n, e)) = failure {
            if failed.as_ref().is_none_or(|(lowest, _)| n < *lowest) {
                failed = Some((n, e));
            }
        }
    }
    if let Some((_, e)) = failed {
        return Err(e);
    }

    done.sort_unstable_by_key(|&(n, _)| n);

    Ok(done.into_iter().map(|(_, result)| result).collect())
}

/// Run `job` on every item, on up to `threads` threads.
pub(crate) fn run_each<I, F>(items: Vec<I>, threads: usize, job: F)
where
    I: Send,
    F: Fn(I) + Sync,
{
    // run hands a job its number, so each item waits in a
    // slot for the job of that number to take it
    let slots: Vec<Mutex<Option<I>>> = items.into_iter().map(|i| Mutex::new(Some(i))).collect();

    run(slots.len(), threads, |n| {
        let item = slots[n]
            .lock()
            .expect("no job panics holding a slot")
            .take();
        job(item.expect("run gives each number to one job"));

        Ok(())
    })
    .expect("no job returns an error");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn results_come_back_in_job_order_on_every_thread_count() {
        for threads in 1..=4 {
            let squares = run(50, threads, |n| Ok(n * n)).unwrap();

            assert_eq!(
                squares,
                (0..50).map(|n| n * n).collect::<Vec<_>>(),
                "{threads} threads"
            );
        }
    }

    #[test]
    fn no_jobs_give_no_results() {
        assert!(run(0, 4, Ok::<usize, Error>).unwrap().is_empty());
    }

    #[test]
    fn the_lowest_failed_job_is_the_one_reported() {
        for threads in 1..=4 {
            let failed = run(50, threads, |n| {
                if n % 7 == 3 {
                    Err(Error::parse(format!("job {n}")))
                } else {
                    Ok(n)
                }
            });

            assert_eq!(
                failed.unwrap_err().to_string(),
                "job 3",
                "{threads} threads"
            );
        }
    }

    #[test]
    fn every_item_is_handed_to_one_job() {
        for threads in 1..=4 {
            let mut out = vec![0usize; 50];
            let items: Vec<(usize, &mut usize)> = out.iter_mut().enumerate().collect();

            run_each(items, threads, |(n, slot)| *slot = n + 1);

            assert_eq!(out, (1..=50).collect::<Vec<_>>(), "{threads} threads");
        }
    }

    #[test]
    fn a_thread_count_of_zero_is_refused() {
        assert!(check(0).is_err());
        assert!(check(1).is_ok());
    }
}
