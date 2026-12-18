"""Native ownership regressions for the temporary QTBUG-149612 guard.

The tiny Objective-C fixture deliberately models Qt's documented parent-ID
ownership contract, so the test exercises native deallocation and cache removal
without relying on a Python mock of either lifecycle.
"""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

from sproutgene.platform import macos_accessibility


ROOT = Path(__file__).resolve().parents[1]


def test_guard_does_not_load_native_code_on_other_platforms(monkeypatch):
    monkeypatch.setattr(macos_accessibility.sys, "platform", "linux")
    monkeypatch.setattr(macos_accessibility.ctypes, "CDLL",
                        lambda *_: pytest.fail("Native bridge must not load on Linux"))
    result = macos_accessibility.install_macos_accessibility_guard()
    assert result.ok and result.status == "not_needed"


@pytest.fixture(scope="module")
def native_library(tmp_path_factory):
    if sys.platform != "darwin":
        pytest.skip("Native Objective-C lifecycle regression requires macOS")
    spec = importlib.util.spec_from_file_location("build_guard", ROOT / "scripts/build_macos_accessibility_guard.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.build_guard(tmp_path_factory.mktemp("accessibility_native"))


_HARNESS = r'''
#import <Foundation/Foundation.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
extern int SGInstallAccessibilityGuard(void);
static int deletedParent, deletedCell, cleanupCount, backgroundStatus;
static void deleteInterface(uint32_t value) {
    if (value == 77) ++deletedParent;
    if (value == 88) ++deletedCell;
}
@interface QMacAccessibilityElement : NSObject {
@public
#ifdef BAD_LAYOUT
    uint64_t axid;
#else
    uint32_t axid;
#endif
    NSString *synthesizedRole;
}
- (BOOL)isManagedByParent;
+ (void)removeElementsFromCache:(NSArray *)elements;
@end
@implementation QMacAccessibilityElement
- (BOOL)isManagedByParent { return synthesizedRole != nil; }
+ (void)removeElementsFromCache:(NSArray *)elements {
    for (QMacAccessibilityElement *item in elements)
        if (item->axid) deleteInterface((uint32_t)item->axid);
}
- (void)dealloc {
    ++cleanupCount;
    deleteInterface((uint32_t)axid);
    [super dealloc];
}
@end
static void *background(void *unused) {
    (void)unused;
    @autoreleasepool { backgroundStatus = SGInstallAccessibilityGuard(); }
    return NULL;
}
int main(void) {
    @autoreleasepool {
        pthread_t thread;
        pthread_create(&thread, NULL, background, NULL);
        pthread_join(thread, NULL);
        int first = SGInstallAccessibilityGuard();
        int second = SGInstallAccessibilityGuard();
        QMacAccessibilityElement *placeholder = [QMacAccessibilityElement new];
        placeholder->axid = 77;
        placeholder->synthesizedRole = @"AXCell";
        QMacAccessibilityElement *real = [QMacAccessibilityElement new];
        real->axid = 88;
        // Mixed arrays must keep real-cell cleanup while skipping borrowed IDs.
        NSArray *elements = [[NSArray alloc] initWithObjects:placeholder, real, nil];
        [QMacAccessibilityElement removeElementsFromCache:elements];
        [elements release];
        int cacheParent = deletedParent, cacheCell = deletedCell;
        deletedParent = deletedCell = 0;
        // Deallocation must still run the original native cleanup for both.
        [placeholder release];
        [real release];
        printf("{\"first\":%d,\"second\":%d,\"background\":%d,"
               "\"cache_parent\":%d,\"cache_cell\":%d,\"dealloc_parent\":%d,"
               "\"dealloc_cell\":%d,\"cleanup\":%d}\n",
               first,second,backgroundStatus,cacheParent,cacheCell,
               deletedParent,deletedCell,cleanupCount);
    }
}
'''


def _run_harness(native_library, tmp_path, *, bad_layout=False):
    source = tmp_path / "ownership.m"
    source.write_text(_HARNESS)
    binary = tmp_path / "ownership"
    command = ["xcrun", "clang", "-fno-objc-arc", "-framework", "Foundation",
               str(source), str(native_library), "-Wl,-rpath," + str(native_library.parent),
               "-o", str(binary)]
    if bad_layout:
        command.insert(2, "-DBAD_LAYOUT")
    subprocess.run(command, check=True, capture_output=True, text=True)
    run = subprocess.run([str(binary)], check=True, capture_output=True, text=True)
    return json.loads(run.stdout)


def test_native_preserves_parent_id_and_real_cell_cleanup(native_library, tmp_path):
    result = _run_harness(native_library, tmp_path)
    assert result == {"first": 0, "second": 1, "background": -1,
                      "cache_parent": 0, "cache_cell": 1,
                      "dealloc_parent": 0, "dealloc_cell": 1, "cleanup": 2}


def test_native_layout_mismatch_leaves_class_untouched(native_library, tmp_path):
    result = _run_harness(native_library, tmp_path, bad_layout=True)
    assert result == {"first": -3, "second": -3, "background": -1,
                      "cache_parent": 1, "cache_cell": 1,
                      "dealloc_parent": 1, "dealloc_cell": 1, "cleanup": 2}


def test_native_requires_cocoa_class(native_library):
    # A clean child process has not imported Qt, so the expected class is absent.
    code = "import ctypes,sys; x=ctypes.CDLL(sys.argv[1]); print(x.SGInstallAccessibilityGuard())"
    result = subprocess.run([sys.executable, "-c", code, str(native_library)],
                            check=True, capture_output=True, text=True)
    assert result.stdout.strip() == "-2"
