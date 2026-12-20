// Included in [Code]. No elevation, registry migration, or directory creation here.
const
  InstallKey = 'Software\SproutGene\WindowsSetup';
  UninstallKey = 'Software\Microsoft\Windows\CurrentVersion\Uninstall\{#ProductId}_is1';

function DriveType(Root: String): Integer;
  external 'GetDriveTypeW@kernel32.dll stdcall';
function Attributes(Path: String): Integer;
  external 'GetFileAttributesW@kernel32.dll stdcall';
function TempFile(Dir, Prefix: String; Unique: Cardinal; Buffer: String): Cardinal;
  external 'GetTempFileNameW@kernel32.dll stdcall';

function SameDir(A, B: String): Boolean;
begin
  Result := CompareText(RemoveBackslashUnlessRoot(A), RemoveBackslashUnlessRoot(B)) = 0;
end;

function InTree(Dir, Root: String): Boolean;
begin
  Result := CompareText(Copy(AddBackslash(Dir), 1, Length(AddBackslash(Root))),
    AddBackslash(Root)) = 0;
end;

function ExistingInstallation(Target: String; var Upgrade: Boolean): String;
var
  Previous, Registered, Uninstaller: String;
begin
  Result := '';
  Upgrade := RegKeyExists(HKCU, UninstallKey) or RegValueExists(HKCU, InstallKey, 'InstallDir');
  if not Upgrade then Exit;
  Result := CustomMessage('BrokenRecord');
  if not RegQueryStringValue(HKCU, InstallKey, 'InstallDir', Previous) then Exit;
  if not RegQueryStringValue(HKCU, UninstallKey, 'InstallLocation', Registered) then Exit;
  if not RegQueryStringValue(HKCU, UninstallKey, 'UninstallString', Uninstaller) then Exit;
  Uninstaller := RemoveQuotes(Uninstaller);
  if (Length(Previous) < 4) or not SameDir(Previous, Registered) or
    not SameDir(Previous, ExtractFileDir(Uninstaller)) or
    (CompareText(Copy(ExtractFileName(Uninstaller), 1, 5), 'unins') <> 0) then Exit;
  if not DirExists(Previous) or not FileExists(Uninstaller) then begin
    Result := CustomMessage('MissingInstall') + #13#10 + Previous;
    Exit;
  end;
  if not SameDir(Previous, Target) then begin
    Result := CustomMessage('MoveInstall') + #13#10 + Previous;
    Exit;
  end;
  Result := '';
end;

function CheckEmpty(Dir: String): String;
var
  Entry: TFindRec;
begin
  Result := CustomMessage('NoAccess');
  if not FindFirst(AddBackslash(Dir) + '*', Entry) then Exit;
  try
    repeat
      if (Entry.Name <> '.') and (Entry.Name <> '..') then begin
        Result := CustomMessage('Occupied');
        Exit;
      end;
    until not FindNext(Entry);
    Result := '';
  finally
    FindClose(Entry);
  end;
end;

function CanWrite(Dir: String): Boolean;
var
  Buffer: String;
  N: Integer;
begin
  Result := False;
  Buffer := StringOfChar(' ', 261);
  // uUnique=0 creates a new file atomically. Never overwrite an existing name.
  if TempFile(Dir, 'SGT', 0, Buffer) = 0 then Exit;
  N := Pos(#0, Buffer);
  if N > 0 then SetLength(Buffer, N - 1);
  if SameDir(ExtractFileDir(Buffer), Dir) then Result := DeleteFile(Buffer);
end;

function DirectoryProblem(Dir: String): String;
var
  Current, Parent, Existing: String;
  Attr, Err: Integer;
  Upgrade: Boolean;
  Available, Total: Int64;
begin
  Dir := RemoveBackslashUnlessRoot(Dir);
  Result := ExistingInstallation(Dir, Upgrade);
  if Result <> '' then Exit;
  Result := CustomMessage('LocalOnly');
  if (Length(Dir) < 4) or (Copy(Dir, 2, 2) <> ':\') then Exit;
  if DriveType(Copy(Dir, 1, 3)) <> 3 then Exit;
  if InTree(Dir, ExpandConstant('{win}')) or InTree(Dir, ExpandConstant('{commonpf32}'))
    or InTree(Dir, ExpandConstant('{commonpf64}')) then Exit;
  // Keep the entire installed path within 259 UTF-16 units, excluding the terminator.
  if Length(AddBackslash(Dir)) + {#LongestEntry} > 259 then begin
    Result := CustomMessage('TooLong');
    Exit;
  end;
  Existing := '';
  Current := Dir;
  repeat
    Attr := Attributes(Current);
    if Attr = -1 then begin
      Err := DLLGetLastError;
      if (Err <> 2) and (Err <> 3) then begin
        Result := CustomMessage('NoAccess');
        Exit;
      end;
    end else begin
      if ((Attr and $400) <> 0) or ((Attr and $10) = 0) then Exit;
      if Existing = '' then Existing := Current;
    end;
    Parent := ExtractFileDir(Current);
    if SameDir(Parent, Current) then Break;
    Current := Parent;
  until Length(Current) < 3;
  Result := CustomMessage('NoAccess');
  if Existing = '' then Exit;
  if Upgrade and not SameDir(Existing, Dir) then Exit;
  if not Upgrade and SameDir(Existing, Dir) then begin
    Result := CheckEmpty(Dir);
    if Result <> '' then Exit;
  end;
  Result := CustomMessage('NoAccess');
  if not GetSpaceOnDisk64(Existing, Available, Total) then Exit;
  if Available < {#PayloadBytes} then begin
    Result := CustomMessage('NoSpace');
    Exit;
  end;
  if not CanWrite(Existing) then Exit;
  Result := '';
end;

function NextButtonClick(CurPageID: Integer): Boolean;
var
  Problem, Dir: String;
begin
  Result := True;
  if CurPageID <> wpSelectDir then Exit;
  Dir := RemoveBackslashUnlessRoot(WizardDirValue);
  Problem := DirectoryProblem(Dir);
  if Problem = '' then begin
    if not WizardSilent and
      (CompareText(ExtractFileName(Dir), '{#Product}') = 0) and
      (CompareText(ExtractFileName(ExtractFileDir(Dir)), '{#Product}') = 0) then
      Result := MsgBox(CustomMessage('NestedDir'), mbConfirmation, MB_YESNO or MB_DEFBUTTON2) = IDYES;
    Exit;
  end;
  Result := False;
  Log('SproutGene directory rejected: ' + Problem);
  if not WizardSilent then MsgBox(Problem, mbError, MB_OK);
end;

function PrepareToInstall(var NeedsRestart: Boolean): String;
begin
  Result := DirectoryProblem(ExpandConstant('{app}'));
  if (Result = '') and AppBusy then Result := CustomMessage('Busy');
  if Result <> '' then Log('SproutGene install rejected: ' + Result);
end;

function UpdateReadyMemo(Space, NewLine, MemoUserInfoInfo, MemoDirInfo, MemoTypeInfo,
  MemoComponentsInfo, MemoGroupInfo, MemoTasksInfo: String): String;
var
  I: Integer;
  Sections: TArrayOfString;
begin
  SetArrayLength(Sections, 7);
  Sections[0] := MemoUserInfoInfo;
  Sections[1] := MemoDirInfo;
  if RegKeyExists(HKCU, UninstallKey) then Sections[2] := CustomMessage('MoveInstall');
  Sections[3] := MemoTypeInfo;
  Sections[4] := MemoComponentsInfo;
  Sections[5] := MemoGroupInfo;
  Sections[6] := MemoTasksInfo;
  Result := '';
  for I := 0 to GetArrayLength(Sections) - 1 do
    if Sections[I] <> '' then begin
      if Result <> '' then Result := Result + NewLine + NewLine;
      Result := Result + Sections[I];
    end;
end;
