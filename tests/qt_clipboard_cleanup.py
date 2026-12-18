"""Keep offscreen test clipboard ownership out of interpreter finalization."""
def clipboard_bytes(clipboard):
    mime = clipboard.mimeData()
    return {} if mime is None else {
        name: bytes(mime.data(name)) for name in mime.formats()
    }


def restore_offscreen_clipboard(app, snapshot):
    """Restore every MIME byte using a QMimeData allocated by native Qt.

    PySide Python-created QMimeData left in the offscreen platform's static
    clipboard can outlive the interpreter. Qt's setText() creates the native
    base object, so its eventual static destruction needs no Python callback.
    This helper is deliberately restricted to the test-only offscreen platform.
    """
    if app.platformName() != "offscreen":
        raise RuntimeError("This test cleanup must not write a native clipboard")
    clipboard = app.clipboard()
    clipboard.setText("")
    native = clipboard.mimeData()
    native.clear()
    for name, payload in snapshot.items():
        native.setData(name, payload)
    clipboard.setMimeData(native)
    if clipboard_bytes(clipboard) != snapshot:
        raise AssertionError("Offscreen clipboard cleanup changed MIME data")
