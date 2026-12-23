// Main-thread only. Sparkle owns the scheduler, download, validation and install.
// Never enter Python on the stack of an AppKit callback. Qt drains these events.
#import <AppKit/AppKit.h>
#import <Sparkle/Sparkle.h>

typedef void (^Choice)(SPUUserUpdateChoice);
static SPUUpdater *engine;
static NSMutableArray<NSDictionary *> *events;
static NSUInteger cycle;
static Choice offer, ready;
static void (^cancelDownload)(void);
static BOOL authorized, manual, cancelling;
static uint64_t bytes, total;

static void sendEvent(NSString *kind, NSDictionary *fields) {
    NSCAssert(NSThread.isMainThread, @"Sparkle must use the GUI thread");
    NSMutableDictionary *message = [fields mutableCopy];
    message[@"kind"] = kind;
    message[@"id"] = @(cycle);
    if ([kind isEqual:@"progress"] && [events.lastObject[@"kind"] isEqual:kind])
        [events removeLastObject];
    [events addObject:message];
}

static NSString *failure(NSError *err) {
    if (!err || cancelling) return @"";
    if (err.code == SUNoUpdateError && [err.domain isEqual:SUSparkleErrorDomain]) {
        NSNumber *reason = err.userInfo[SPUNoUpdateFoundReasonKey];
        switch (reason.integerValue) {
            case SPUNoUpdateFoundReasonSystemIsTooOld:
            case SPUNoUpdateFoundReasonSystemIsTooNew:
            case SPUNoUpdateFoundReasonHardwareDoesNotSupportARM64: return @"system";
            case SPUNoUpdateFoundReasonOnLatestVersion:
            case SPUNoUpdateFoundReasonOnNewerThanLatestVersion: return @"latest";
            default: return @"none";
        }
    }
    NSString *reason = @"install";
    for (int i=0; err && i<6; ++i, err=err.userInfo[NSUnderlyingErrorKey]) {
        if ([err.domain isEqual:NSURLErrorDomain]) {
            if (err.code == NSURLErrorCannotWriteToFile || err.code == NSURLErrorCannotCreateFile)
                return @"disk";
            return err.code <= -1200 && err.code >= -1206 ? @"verification" : @"network";
        }
        if ([err.domain isEqual:NSCocoaErrorDomain] && err.code==NSFileWriteOutOfSpaceError)
            return @"disk";
        if (![err.domain isEqual:SUSparkleErrorDomain]) continue;
        switch (err.code) {
            case SUAppcastParseError: case SUSignatureError: case SUValidationError:
            case SUDowngradeError: case SUNotValidUpdateError: return @"verification";
            case SURunningFromDiskImageError: case SURunningTranslocated:
            case SUInstallationWriteNoPermissionError: return @"location";
            case SUAppcastError: case SUDownloadError: reason=@"network"; break;
            case SUInstallationCanceledError: return @"cancelled";
        }
    }
    return reason;
}

@interface SGDriver : NSObject <SPUUpdaterDelegate,SPUUserDriver>
@end
@implementation SGDriver
- (NSString *)feedURLStringForUpdater:(SPUUpdater *)u {
    return [NSBundle.mainBundle objectForInfoDictionaryKey:@"SUFeedURL"];
}
- (BOOL)updater:(SPUUpdater *)u mayPerformUpdateCheck:(SPUUpdateCheck)check error:(NSError **)error {
    manual = check == SPUUpdateCheckUpdates;
    if (!manual && (!authorized || !u.automaticallyChecksForUpdates)) {
        if (error) *error=[NSError errorWithDomain:NSCocoaErrorDomain code:NSUserCancelledError userInfo:nil];
        return NO;
    }
    ++cycle;
    cancelling = NO;
    bytes = total = 0;
    sendEvent(@"begin", @{@"manual":@(manual)});
    return YES;
}
- (void)showUpdatePermissionRequest:(SPUUpdatePermissionRequest *)request reply:(void (^)(SUUpdatePermissionResponse *))reply {
    reply([[SUUpdatePermissionResponse alloc] initWithAutomaticUpdateChecks:NO sendSystemProfile:NO]);
}
- (void)showUserInitiatedUpdateCheckWithCancellation:(void (^)(void))cancel {
    cancelDownload = [cancel copy];
}
- (void)showUpdateFoundWithAppcastItem:(SUAppcastItem *)item state:(SPUUserUpdateState *)state reply:(Choice)reply {
    cancelDownload=nil;
    // Never resume a previous install without a new preflight.
    if (state.stage == SPUUserUpdateStageInstalling) {
        sendEvent(@"blocked", @{@"reason":@"interrupted"});
        reply(SPUUserUpdateChoiceSkip);
        return;
    }
    if (cancelling || item.informationOnlyUpdate || item.isDeltaUpdate || !item.fileURL) {
        if (!cancelling) sendEvent(@"blocked", @{@"reason":@"verification"});
        reply(SPUUserUpdateChoiceDismiss);
        return;
    }
    offer = [reply copy];
    total = item.contentLength;
    sendEvent(@"offer", @{@"version":item.versionString, @"size":@(total),
                          @"notes":item.itemDescription ?: @"", @"minimum":item.minimumSystemVersion ?: @"",
                          @"url":item.fileURL.absoluteString ?: @""});
}
- (BOOL)updater:(SPUUpdater *)u shouldDownloadReleaseNotesForUpdate:(SUAppcastItem *)item {return NO;}
- (void)showUpdateReleaseNotesWithDownloadData:(SPUDownloadData *)data {}
- (void)showUpdateReleaseNotesFailedToDownloadWithError:(NSError *)error {}
- (void)showUpdateNotFoundWithError:(NSError *)e acknowledgement:(void (^)(void))ack {ack();}
- (void)showUpdaterError:(NSError *)e acknowledgement:(void (^)(void))ack {ack();}
- (void)showDownloadInitiatedWithCancellation:(void (^)(void))cancel {
    if (cancelling) {cancel();return;}
    cancelDownload=[cancel copy];
    sendEvent(@"download", @{});
}
- (void)showDownloadDidReceiveExpectedContentLength:(uint64_t)length {total=length;}
- (void)showDownloadDidReceiveDataOfLength:(uint64_t)length {
    bytes+=length;
    sendEvent(@"progress", @{@"bytes":@(bytes),@"total":@(total)});
}
- (void)showDownloadDidStartExtractingUpdate {
    cancelDownload=nil;
    sendEvent(@"verify", @{});
}
- (void)showExtractionReceivedProgress:(double)progress {}
- (void)showReadyToInstallAndRelaunch:(Choice)reply {
    cancelDownload=nil;
    if (cancelling) {reply(SPUUserUpdateChoiceSkip);return;}
    ready=[reply copy];
    sendEvent(@"ready", @{});
}
- (void)showInstallingUpdateWithApplicationTerminated:(BOOL)term retryTerminatingApplication:(void (^)(void))retry {
    if (!term) sendEvent(@"terminating", @{});
}
- (void)showUpdateInstalledAndRelaunched:(BOOL)r acknowledgement:(void (^)(void))ack {ack();}
- (void)dismissUpdateInstallation {}
- (void)updater:(SPUUpdater *)u didFinishUpdateCycleForUpdateCheck:(SPUUpdateCheck)check error:(NSError *)e {
    offer=nil; ready=nil; cancelDownload=nil;
    sendEvent(@"end", @{@"reason":failure(e)});
}
@end

static SGDriver *owner;
int sg_start(int permission) {
    if (!NSThread.isMainThread || owner) return 0;
    authorized=permission;
    events=[NSMutableArray new];
    owner=[SGDriver new];
    NSBundle *bundle=NSBundle.mainBundle;
    engine=[[SPUUpdater alloc] initWithHostBundle:bundle applicationBundle:bundle userDriver:owner delegate:owner];
    NSError *e=nil;
    if (![engine startUpdater:&e]) return 0;
    if (!authorized && engine.automaticallyChecksForUpdates) engine.automaticallyChecksForUpdates=NO;
    return 1;
}
int sg_auto(void) {return engine.automaticallyChecksForUpdates;}
void sg_set_auto(int on) {
    authorized=YES;
    engine.automaticallyChecksForUpdates=on;
}
int sg_check(void) {
    if (engine.sessionInProgress || !engine.canCheckForUpdates || events.count) return 0;
    [engine checkForUpdates];
    return 1;
}
int sg_has_peer(void) {
    NSBundle *app=NSBundle.mainBundle;
    for (NSRunningApplication *other in [NSRunningApplication runningApplicationsWithBundleIdentifier:app.bundleIdentifier])
        if (other.processIdentifier!=NSProcessInfo.processInfo.processIdentifier &&
            [other.bundleURL.URLByResolvingSymlinksInPath isEqual:app.bundleURL.URLByResolvingSymlinksInPath]) return 1;
    return 0;
}
const char *sg_next(void) {
    static NSString *json;
    if (!events.count) return NULL;
    NSData *data=[NSJSONSerialization dataWithJSONObject:events.firstObject options:0 error:NULL];
    [events removeObjectAtIndex:0];
    json=[[NSString alloc] initWithData:data encoding:NSUTF8StringEncoding];
    return json.UTF8String;
}
// 1 accept offer, 2 dismiss, 3 skip this version, 4 install, 5 cancel.
int sg_answer(unsigned long token, int command) {
    if (token!=cycle) return 0;
    if (command==5) {
        if (cancelling) return 1;
        cancelling=YES;
        if (ready) {Choice f=ready;ready=nil;f(SPUUserUpdateChoiceSkip);}
        else if (offer) {Choice f=offer;offer=nil;f(SPUUserUpdateChoiceDismiss);}
        else if (cancelDownload) {void (^f)(void)=cancelDownload;cancelDownload=nil;f();}
        // Between download and ready the next callback will cancel the install.
        return 1;
    }
    if (cancelling) return 0;
    if (offer && command>=1 && command<=3) {
        Choice f=offer;offer=nil;
        f(command==1 ? SPUUserUpdateChoiceInstall : command==2 ? SPUUserUpdateChoiceDismiss : SPUUserUpdateChoiceSkip);
        return 1;
    }
    if (ready && command==4) {
        Choice f=ready;ready=nil;f(SPUUserUpdateChoiceInstall);
        return 1;
    }
    return 0;
}
