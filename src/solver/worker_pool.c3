module collision;

import std::math;
import std::thread;
import std::os; // num_cpu: std::thread::cpu answers 1 on Android

// Runtime-sized worker pool for the physics solver.
//
// The stdlib ThreadPool takes its size as a compile-time template parameter,
// so the worker count could never match the user's actual CPU. This pool is
// sized at init time (defaulting to the machine's core count) and its push()
// blocks on a condition variable when the queue is full, where the stdlib
// pool spin-locks.

// Upper bound on workers — also sizes the solver's fixed per-worker scratch
// arrays (e.g. island buckets), so it must stay a compile-time constant.
const sz MAX_WORKER_THREADS = 32;

<*
 Worker count used when PhysicsWorld.thread_count is 0: all cores minus one
 for the main thread, clamped to [1, MAX_WORKER_THREADS].
*>
fn sz default_worker_count()
{
	$if $defined(os::num_cpu):
		return (sz)math::clamp(os::num_cpu() - 1, 1, (int)MAX_WORKER_THREADS);
	$else
		return 1;
	$endif
}

struct WorkItem @local
{
	ThreadFn func;
	void* arg;
}

<*
 Everything the workers touch, in one heap block they co-own.

 Not inlined into `WorkerPool`: workers hold a pointer to this block for their whole
 life, so it must outlive the handle (and a pool that is never destroyed must not
 leave workers parked on a dead stack frame). It also makes the handle safe to move.
*>
struct PoolState @local
{
	Mutex mutex;
	ConditionVariable work_ready; // Signaled when work is queued or the pool stops
	ConditionVariable work_done; // Signaled when queue and in-flight work drain
	ConditionVariable space_free; // Signaled when a queue slot frees up
	Thread[] threads;
	WorkItem[] queue; // Ring buffer
	sz queue_head;
	sz queue_len;
	sz in_flight; // Items currently being executed by workers
	sz spawned; // Threads successfully created (for partial-init cleanup)
	bool stop;
}

struct WorkerPool
{
	PoolState* state;
	bool initialized;
}

fn sz WorkerPool.workers(&self)
{
	$if env::WASM:
		return self.initialized ? 1 : 0;
	$else
		// Zero before init: the solver reads this before `run_step` has initialized anything.
		if (self.state == null) return 0;
		return self.state.threads.len;
	$endif
}

<*
 @require !self.initialized : `WorkerPool must not be already initialized`
 @require workers > 0 : `Need at least one worker`
*>
fn void? WorkerPool.init(&self, sz workers)
{
	$if env::WASM:
		*self = { .state = null, .initialized = true };
		return;
	$else
		workers = math::min(workers, MAX_WORKER_THREADS);

		*self = { .state = mem::new(PoolState), .initialized = true };
		defer catch self.destroy();

		PoolState* state = self.state;
		state.mutex.init()!;
		state.work_ready.init()!;
		state.work_done.init()!;
		state.space_free.init()!;
		state.threads = mem::new_array(Thread, workers);
		state.queue = mem::new_array(WorkItem, workers * 4);

		foreach (&thread : state.threads)
		{
			thread.create(&worker_main, state)!;
			state.spawned++;
		}
	$endif
}

fn int worker_main(void* arg) @local
{
	PoolState* pool = (PoolState*)arg;

	while (true)
	{
		pool.mutex.lock();
		while (pool.queue_len == 0 && !pool.stop)
		{
			pool.work_ready.wait(&pool.mutex);
		}
		if (pool.queue_len == 0)
		{
			// stop requested and the queue is drained
			pool.mutex.unlock();
			return 0;
		}

		WorkItem item = pool.queue[pool.queue_head];
		pool.queue_head = (pool.queue_head + 1) % pool.queue.len;
		pool.queue_len--;
		pool.in_flight++;
		pool.space_free.signal();
		pool.mutex.unlock();

		item.func(item.arg);

		pool.mutex.lock();
		pool.in_flight--;
		if (pool.queue_len == 0 && pool.in_flight == 0)
		{
			pool.work_done.broadcast();
		}
		pool.mutex.unlock();
	}
}

<*
 Queue a job. Blocks (without spinning) while the queue is full.
*>
fn void WorkerPool.push(&self, ThreadFn func, void* arg)
{
	$if env::WASM:
		func(arg);
		return;
	$else
		PoolState* pool = self.state;

		pool.mutex.lock();
		while (pool.queue_len == pool.queue.len)
		{
			pool.space_free.wait(&pool.mutex);
		}
		sz tail = (pool.queue_head + pool.queue_len) % pool.queue.len;
		pool.queue[tail] = { .func = func, .arg = arg };
		pool.queue_len++;
		pool.work_ready.signal();
		pool.mutex.unlock();
	$endif
}

<*
 Wait until all queued and in-flight work has completed.
*>
fn void WorkerPool.join(&self)
{
	$if env::WASM:
		return;
	$else
		if (!self.initialized) return;

		PoolState* pool = self.state;

		pool.mutex.lock();
		while (pool.queue_len > 0 || pool.in_flight > 0)
		{
			pool.work_done.wait(&pool.mutex);
		}
		pool.mutex.unlock();
	$endif
}

<*
 Stop the workers (remaining queued work is still processed), join them,
 and release all resources. Safe to call on a partially initialized pool.
*>
fn void WorkerPool.destroy(&self)
{
	$if env::WASM:
		*self = { };
		return;
	$else
		if (!self.initialized) return;

		PoolState* pool = self.state;
		if (pool == null)
		{
			*self = { };
			return;
		}

		if (pool.spawned > 0)
		{
			pool.mutex.lock();
			pool.stop = true;
			pool.work_ready.broadcast();
			pool.mutex.unlock();

			foreach (&thread : pool.threads[:pool.spawned])
			{
				thread.join();
			}
		}

		pool.mutex.destroy();
		pool.work_ready.destroy();
		pool.work_done.destroy();
		pool.space_free.destroy();
		if (pool.threads.ptr != null) mem::free(pool.threads.ptr);
		if (pool.queue.ptr != null) mem::free(pool.queue.ptr);
		// Last: every worker has been joined, so nothing dereferences this block any more.
		mem::free(pool);
		*self = { };
	$endif
}
