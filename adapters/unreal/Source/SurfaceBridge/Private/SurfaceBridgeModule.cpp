#include "SurfaceBridgeModule.h"

#include "HAL/PlatformProcess.h"
#include "Interfaces/IPluginManager.h"
#include "Misc/Paths.h"
#include "SurfaceWorld.hpp"

IMPLEMENT_MODULE(FSurfaceBridgeModule, SurfaceBridge)

void FSurfaceBridgeModule::StartupModule()
{
    const TSharedPtr<IPlugin> Plugin = IPluginManager::Get().FindPlugin(TEXT("SurfaceBridge"));
    if (Plugin.IsValid())
    {
        const FString Path = FPaths::Combine(Plugin->GetBaseDir(), TEXT("Binaries/Win64/surface_bridge.dll"));
        Library = FPlatformProcess::GetDllHandle(*Path);
    }
    if (!Library || !FPlatformProcess::GetDllExport(Library, TEXT("sc_version")) ||
        !FPlatformProcess::GetDllExport(Library, TEXT("sc_fit")) || sc_version() != SC_ABI)
    {
        UE_LOG(LogTemp, Error, TEXT("SurfaceBridge: missing or incompatible surface_bridge.dll"));
        ShutdownModule();
    }
}

bool FSurfaceBridgeModule::IsReady()
{
    const auto* Module = FModuleManager::GetModulePtr<FSurfaceBridgeModule>(TEXT("SurfaceBridge"));
    return Module && Module->Library;
}

void FSurfaceBridgeModule::ShutdownModule()
{
    if (Library)
    {
        FPlatformProcess::FreeDllHandle(Library);
        Library = nullptr;
    }
}
