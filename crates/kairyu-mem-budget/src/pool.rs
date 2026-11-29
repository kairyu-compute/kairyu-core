//! Thread-safe accounted memory budget pool with RAII byte reservations.

use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Arc;

use crate::BudgetMode;

#[derive(Debug)]
struct PoolState {
    limit_bytes: usize,
    mode: BudgetMode,
    reserved_bytes: AtomicUsize,
    peak_reserved_bytes: AtomicUsize,
    grant_count: AtomicU64,
    rejection_count: AtomicU64,
}

impl PoolState {
    fn new(limit_bytes: usize, mode: BudgetMode) -> Self {
        Self {
            limit_bytes,
            mode,
            reserved_bytes: AtomicUsize::new(0),
            peak_reserved_bytes: AtomicUsize::new(0),
            grant_count: AtomicU64::new(0),
            rejection_count: AtomicU64::new(0),
        }
    }

    #[inline]
    fn try_add_bytes(&self, bytes: usize) -> bool {
        let mut current = self.reserved_bytes.load(Ordering::Acquire);
        loop {
            let Some(next) = current.checked_add(bytes) else {
                self.rejection_count.fetch_add(1, Ordering::Relaxed);
                return false;
            };
            if next > self.limit_bytes {
                self.rejection_count.fetch_add(1, Ordering::Relaxed);
                return false;
            }
            match self.reserved_bytes.compare_exchange_weak(
                current,
                next,
                Ordering::AcqRel,
                Ordering::Acquire,
            ) {
                Ok(_) => {
                    self.peak_reserved_bytes.fetch_max(next, Ordering::Relaxed);
                    self.grant_count.fetch_add(1, Ordering::Relaxed);
                    return true;
                }
                Err(observed) => current = observed,
            }
        }
    }

    #[inline]
    fn sub_bytes(&self, bytes: usize) {
        if bytes > 0 {
            self.reserved_bytes.fetch_sub(bytes, Ordering::AcqRel);
        }
    }
}

/// Snapshot of counters for an [`AccountedBudgetPool`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PoolStats {
    pub mode: BudgetMode,
    pub limit_bytes: usize,
    pub current_reserved_bytes: usize,
    pub peak_reserved_bytes: usize,
    pub grant_count: u64,
    pub rejection_count: u64,
}

/// RAII token representing reserved bytes in a [`MemoryController`].
///
/// Dropping a `MemoryReservation` atomically releases its reserved bytes back
/// to the originating [`AccountedBudgetPool`]. This type deliberately does not
/// implement `Clone` or `Copy` so a reservation can never be double-released.
#[derive(Debug)]
pub struct MemoryReservation {
    bytes: usize,
    pool: Option<Arc<PoolState>>,
}

impl MemoryReservation {
    /// Construct an untracked reservation for custom advisory controllers.
    #[inline]
    pub fn untracked(bytes: usize) -> Self {
        Self { bytes, pool: None }
    }

    #[inline]
    fn from_pool(bytes: usize, pool: Arc<PoolState>) -> Self {
        Self {
            bytes,
            pool: Some(pool),
        }
    }

    /// Return the number of bytes currently held by this reservation.
    #[inline]
    pub fn bytes(&self) -> usize {
        self.bytes
    }

    /// Shrink this reservation to `new_bytes`, atomically returning the surplus
    /// bytes to the owning pool. Does nothing if `new_bytes >= self.bytes`.
    #[inline]
    pub fn shrink_to(&mut self, new_bytes: usize) {
        if new_bytes < self.bytes {
            let delta = self.bytes - new_bytes;
            if let Some(ref pool) = self.pool {
                pool.sub_bytes(delta);
            }
            self.bytes = new_bytes;
        }
    }

    /// Attempt to atomically extend this reservation by `additional_bytes`.
    /// Returns `true` on success and leaves the reservation unchanged on failure.
    #[inline]
    pub fn try_grow(&mut self, additional_bytes: usize) -> bool {
        if additional_bytes == 0 {
            return true;
        }
        let Some(next_total) = self.bytes.checked_add(additional_bytes) else {
            return false;
        };
        if let Some(ref pool) = self.pool {
            if !pool.try_add_bytes(additional_bytes) {
                return false;
            }
        }
        self.bytes = next_total;
        true
    }

    /// Explicitly release this reservation now.
    #[inline]
    pub fn release(self) {
        drop(self);
    }
}

impl Drop for MemoryReservation {
    fn drop(&mut self) {
        if self.bytes > 0 {
            if let Some(ref pool) = self.pool {
                pool.sub_bytes(self.bytes);
            }
            self.bytes = 0;
        }
    }
}

/// Resource-accounting contract implemented by memory controllers across Kairyu Core.
pub trait MemoryController: Send + Sync {
    /// Enforcement level of this controller.
    fn mode(&self) -> BudgetMode;

    /// Maximum byte limit tracked by this controller.
    fn limit_bytes(&self) -> usize;

    /// Bytes currently reserved across all active [`MemoryReservation`] handles.
    fn current_reserved_bytes(&self) -> usize;

    /// Attempt to atomically reserve `bytes` from the controller.
    /// Returns `None` if reserving `bytes` would exceed [`Self::limit_bytes`].
    fn try_reserve(&self, bytes: usize) -> Option<MemoryReservation>;
}

impl<T: MemoryController + ?Sized> MemoryController for Arc<T> {
    #[inline]
    fn mode(&self) -> BudgetMode {
        (**self).mode()
    }

    #[inline]
    fn limit_bytes(&self) -> usize {
        (**self).limit_bytes()
    }

    #[inline]
    fn current_reserved_bytes(&self) -> usize {
        (**self).current_reserved_bytes()
    }

    #[inline]
    fn try_reserve(&self, bytes: usize) -> Option<MemoryReservation> {
        (**self).try_reserve(bytes)
    }
}

/// Lock-free atomic byte pool implementing [`MemoryController`] with peak
/// watermark tracking and rejection counters.
///
/// Cloning an `AccountedBudgetPool` shares the same underlying atomic counters.
#[derive(Debug, Clone)]
pub struct AccountedBudgetPool {
    state: Arc<PoolState>,
}

impl AccountedBudgetPool {
    /// Create a new pool in [`BudgetMode::Accounted`] with the given byte ceiling.
    pub fn new(limit_bytes: usize) -> Self {
        Self::with_mode(limit_bytes, BudgetMode::Accounted)
    }

    /// Create a new pool with an explicit [`BudgetMode`] and byte ceiling.
    pub fn with_mode(limit_bytes: usize, mode: BudgetMode) -> Self {
        Self {
            state: Arc::new(PoolState::new(limit_bytes, mode)),
        }
    }

    /// Enforcement mode of this pool.
    #[inline]
    pub fn mode(&self) -> BudgetMode {
        self.state.mode
    }

    /// Maximum byte limit tracked by this pool.
    #[inline]
    pub fn limit_bytes(&self) -> usize {
        self.state.limit_bytes
    }

    /// Bytes currently held across all live [`MemoryReservation`] handles.
    #[inline]
    pub fn current_reserved_bytes(&self) -> usize {
        self.state.reserved_bytes.load(Ordering::Acquire)
    }

    /// Attempt to atomically reserve `bytes` from this pool.
    #[inline]
    pub fn try_reserve(&self, bytes: usize) -> Option<MemoryReservation> {
        if self.state.try_add_bytes(bytes) {
            Some(MemoryReservation::from_pool(bytes, Arc::clone(&self.state)))
        } else {
            None
        }
    }

    /// Return remaining unreserved bytes under the pool ceiling.
    #[inline]
    pub fn available_bytes(&self) -> usize {
        self.state
            .limit_bytes
            .saturating_sub(self.current_reserved_bytes())
    }

    /// Return the highest simultaneous reserved byte watermark observed.
    #[inline]
    pub fn peak_reserved_bytes(&self) -> usize {
        self.state.peak_reserved_bytes.load(Ordering::Relaxed)
    }

    /// Return the total number of rejected reservation attempts.
    #[inline]
    pub fn rejection_count(&self) -> u64 {
        self.state.rejection_count.load(Ordering::Relaxed)
    }

    /// Return the total number of granted reservation attempts (including grows).
    #[inline]
    pub fn grant_count(&self) -> u64 {
        self.state.grant_count.load(Ordering::Relaxed)
    }

    /// Capture a diagnostic snapshot of pool limits and counters.
    #[inline]
    pub fn stats(&self) -> PoolStats {
        PoolStats {
            mode: self.state.mode,
            limit_bytes: self.state.limit_bytes,
            current_reserved_bytes: self.current_reserved_bytes(),
            peak_reserved_bytes: self.peak_reserved_bytes(),
            grant_count: self.grant_count(),
            rejection_count: self.rejection_count(),
        }
    }
}

impl MemoryController for AccountedBudgetPool {
    #[inline]
    fn mode(&self) -> BudgetMode {
        self.state.mode
    }

    #[inline]
    fn limit_bytes(&self) -> usize {
        self.state.limit_bytes
    }

    #[inline]
    fn current_reserved_bytes(&self) -> usize {
        self.state.reserved_bytes.load(Ordering::Acquire)
    }

    #[inline]
    fn try_reserve(&self, bytes: usize) -> Option<MemoryReservation> {
        if self.state.try_add_bytes(bytes) {
            Some(MemoryReservation::from_pool(bytes, Arc::clone(&self.state)))
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::thread;

    #[test]
    fn raii_drop_and_shrink_grow_accounting() {
        let pool = AccountedBudgetPool::new(1024);
        assert_eq!(pool.mode(), BudgetMode::Accounted);
        assert_eq!(pool.limit_bytes(), 1024);
        assert_eq!(pool.current_reserved_bytes(), 0);

        {
            let mut r1 = pool.try_reserve(600).expect("600 <= 1024");
            assert_eq!(r1.bytes(), 600);
            assert_eq!(pool.current_reserved_bytes(), 600);
            assert_eq!(pool.peak_reserved_bytes(), 600);

            assert!(pool.try_reserve(500).is_none());
            assert_eq!(pool.rejection_count(), 1);

            let r2 = pool.try_reserve(400).expect("1000 <= 1024");
            assert_eq!(pool.current_reserved_bytes(), 1000);
            assert_eq!(pool.peak_reserved_bytes(), 1000);

            r1.shrink_to(250);
            assert_eq!(r1.bytes(), 250);
            assert_eq!(pool.current_reserved_bytes(), 650);

            assert!(r1.try_grow(350));
            assert_eq!(r1.bytes(), 600);
            assert_eq!(pool.current_reserved_bytes(), 1000);
            assert!(!r1.try_grow(100));
            assert_eq!(pool.rejection_count(), 2);

            drop(r2);
            assert_eq!(pool.current_reserved_bytes(), 600);
        }

        assert_eq!(pool.current_reserved_bytes(), 0);
        assert_eq!(pool.available_bytes(), 1024);
        assert_eq!(pool.peak_reserved_bytes(), 1000);
        assert_eq!(pool.grant_count(), 3);
        assert_eq!(pool.rejection_count(), 2);
    }

    #[test]
    fn reservation_survives_pool_handle_drop() {
        let res = {
            let pool = AccountedBudgetPool::new(4096);
            pool.try_reserve(1024).unwrap()
        };
        assert_eq!(res.bytes(), 1024);
        drop(res);
    }

    #[test]
    fn concurrent_reservations_never_exceed_limit() {
        let limit = 4096usize;
        let pool = Arc::new(AccountedBudgetPool::new(limit));
        let mut handles = Vec::new();

        for _ in 0..8 {
            let p = Arc::clone(&pool);
            handles.push(thread::spawn(move || {
                let mut held = Vec::new();
                for i in 0..500usize {
                    let req = ((i % 7) + 1) * 128;
                    if let Some(r) = p.try_reserve(req) {
                        assert!(p.current_reserved_bytes() <= limit);
                        held.push(r);
                    }
                    if held.len() >= 3 {
                        held.remove(0);
                    }
                }
                drop(held);
            }));
        }

        for h in handles {
            h.join().unwrap();
        }

        assert_eq!(pool.current_reserved_bytes(), 0);
        assert!(pool.peak_reserved_bytes() <= limit);
        assert!(pool.grant_count() > 0);
    }
}
