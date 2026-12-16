"""Share immutable dependency identifiers; preserve all mathematical records.

This module is opt-in. The ordinary production wrapper remains unchanged.
One processed S task supplies one compact Key to all of its parent indexes.
The loader also shares equal immutable Keys without changing hashes or values.
"""
import gc
import gzip
import pickle
from collections import OrderedDict
from efficient_b2_restart import BoundedCache
import compressed_polynomial_keys as keys
import construct_route_pool as construction


def process_task_with_shared_key(self, item):
    # Same base reduction and dependency traversal as RoutePoolConstruction.
    super(construction.RoutePoolConstruction, self).process_task(item)
    task = self.tasks[item[2]]
    key = keys.pack(item[2])
    for pid in self.task_dependencies(task):
        self.checks_by_parent[pid].add(key)


class _CheckpointCache(BoundedCache):
    # Legacy dict-subclass pickles populate entries before restoring attributes.
    def __new__(cls):
        cache = super().__new__(cls)
        cache.capacity = float('inf')
        cache.recency = OrderedDict()
        cache.evictions = 0
        return cache


class SharedKeyUnpickler(pickle.Unpickler):
    def __init__(self, stream):
        super().__init__(stream)
        self.key_pool = {}

    def restore_key(self, data):
        old = self.key_pool.get(data)
        if old is not None:
            return old
        result = keys.restore_key(data)
        self.key_pool[data] = result
        return result

    def find_class(self, module, name):
        if (module, name) == ('efficient_b2_restart', 'BoundedCache'):
            return _CheckpointCache
        if module == 'compressed_polynomial_keys' and name == 'restore_key':
            return self.restore_key
        return super().find_class(module, name)


def load_shared(path):
    enabled = gc.isenabled()
    if enabled:
        gc.disable()
    try:
        with gzip.open(path, 'rb') as stream:
            reader = SharedKeyUnpickler(stream)
            result = reader.load()
            reader.key_pool.clear()
            del reader
            return result
    finally:
        if enabled:
            gc.enable()


def install():
    construction.RoutePoolConstruction.process_task = process_task_with_shared_key
    import checkpoint_io
    checkpoint_io.load = load_shared
