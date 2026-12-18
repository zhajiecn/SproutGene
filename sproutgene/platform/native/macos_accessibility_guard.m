// Temporary workaround for QTBUG-149612, matching Qt Gerrit change 765434.
// Qt's synthesized Cocoa table elements borrow their parent's accessibility ID.
// They must not delete that interface when a real cell replaces the placeholder.
// This bridge intentionally keeps accessibility and selected cells enabled.
// Remove after moving to a Qt release containing the upstream ownership fix.
#import <Foundation/Foundation.h>
#import <objc/runtime.h>
#include <pthread.h>
#include <stdint.h>
#include <stddef.h>
#include <string.h>

static pthread_mutex_t installMutex = PTHREAD_MUTEX_INITIALIZER;
static BOOL installed = NO;
static ptrdiff_t idOffset;
static BOOL (*managedByParent)(id, SEL);
static void (*originalDealloc)(id, SEL);
static void (*originalRemove)(id, SEL, NSArray *);
static SEL managedSelector;

static void guardedDealloc(id element, SEL selector)
{
    if (managedByParent(element, managedSelector)) {
        // The original implementation calls deleteInterface(axid). An ID of 0
        // is absent from Qt's cache and is a no-op. All other cleanup is kept.
        uint32_t *accessibilityId = (uint32_t *)((char *)(void *)element + idOffset);
        *accessibilityId = 0;
    }
    originalDealloc(element, selector);
}

static void guardedRemove(id cls, SEL selector, NSArray *elements)
{
    NSMutableArray *owned = [[NSMutableArray alloc] initWithCapacity:elements.count];
    for (id element in elements) {
        if (!managedByParent(element, managedSelector))
            [owned addObject:element];
    }
    originalRemove(cls, selector, owned);
    [owned release];
}

static BOOL returnsType(Method method, const char *type, unsigned arguments)
{
    if (!method || method_getNumberOfArguments(method) != arguments)
        return NO;
    char actual[32] = {0};
    method_getReturnType(method, actual, sizeof(actual));
    return strcmp(actual, type) == 0;
}

// 0: installed; 1: already installed. Negative statuses never modify the class.
// -1: not main thread; -2: class absent; -3: unexpected ivars/layout;
// -4: unexpected method signatures; -5: class does not own required methods.
__attribute__((visibility("default")))
int SGInstallAccessibilityGuard(void)
{
    if (![NSThread isMainThread])
        return -1;
    pthread_mutex_lock(&installMutex);
    if (installed) {
        pthread_mutex_unlock(&installMutex);
        return 1;
    }

    int result = 0;
    Class cls = objc_getClass("QMacAccessibilityElement");
    if (!cls) { result = -2; goto done; }
    Ivar identifier = class_getInstanceVariable(cls, "axid");
    Ivar role = class_getInstanceVariable(cls, "synthesizedRole");
    size_t size = class_getInstanceSize(cls);
    if (!identifier || !role || strcmp(ivar_getTypeEncoding(identifier), "I") != 0
        || ivar_getTypeEncoding(role)[0] != '@'
        || ivar_getOffset(identifier) < (ptrdiff_t)sizeof(void *)
        || ivar_getOffset(identifier) % _Alignof(uint32_t) != 0
        || (size_t)ivar_getOffset(identifier) + sizeof(uint32_t) > size
        || (size_t)ivar_getOffset(role) + sizeof(void *) > size) {
        result = -3; goto done;
    }

    SEL deallocSelector = sel_registerName("dealloc");
    SEL removeSelector = sel_registerName("removeElementsFromCache:");
    managedSelector = sel_registerName("isManagedByParent");
    Method deallocMethod = class_getInstanceMethod(cls, deallocSelector);
    Method removeMethod = class_getClassMethod(cls, removeSelector);
    Method managedMethod = class_getInstanceMethod(cls, managedSelector);
    if (!returnsType(deallocMethod, "v", 2) || !returnsType(removeMethod, "v", 3)
        || !(returnsType(managedMethod, "B", 2) || returnsType(managedMethod, "c", 2))) {
        result = -4; goto done;
    }
    char argument[32] = {0};
    method_getArgumentType(removeMethod, 2, argument, sizeof(argument));
    if (argument[0] != '@') { result = -4; goto done; }
    // Avoid ever replacing an inherited NSObject implementation.
    if (deallocMethod == class_getInstanceMethod(class_getSuperclass(cls), deallocSelector)
        || removeMethod == class_getClassMethod(class_getSuperclass(cls), removeSelector)) {
        result = -5; goto done;
    }

    idOffset = ivar_getOffset(identifier);
    managedByParent = (BOOL (*)(id, SEL))method_getImplementation(managedMethod);
    originalDealloc = (void (*)(id, SEL))method_getImplementation(deallocMethod);
    originalRemove = (void (*)(id, SEL, NSArray *))method_getImplementation(removeMethod);
    method_setImplementation(removeMethod, (IMP)guardedRemove);
    method_setImplementation(deallocMethod, (IMP)guardedDealloc);
    installed = YES;
done:
    pthread_mutex_unlock(&installMutex);
    return result;
}
