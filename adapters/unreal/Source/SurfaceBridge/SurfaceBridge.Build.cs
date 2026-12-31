using System.IO;
using UnrealBuildTool;

public class SurfaceBridge : ModuleRules
{
    public SurfaceBridge(ReadOnlyTargetRules Target) : base(Target)
    {
        PCHUsage = PCHUsageMode.UseExplicitOrSharedPCHs;
        PublicDependencyModuleNames.Add("Core");
        PrivateDependencyModuleNames.Add("Projects");

        string Sdk = Path.Combine(PluginDirectory, "ThirdParty");
        string Headers = Path.Combine(Sdk, "include");
        if (!File.Exists(Path.Combine(Headers, "surface_bridge.h")))
            Headers = Path.GetFullPath(Path.Combine(PluginDirectory, "..", "native"));

        PublicSystemIncludePaths.Add(Headers);
        PublicAdditionalLibraries.Add(Path.Combine(Sdk, "lib", "Win64", "surface_bridge.lib"));
        PublicDelayLoadDLLs.Add("surface_bridge.dll");
        RuntimeDependencies.Add(Path.Combine(PluginDirectory, "Binaries", "Win64", "surface_bridge.dll"));
    }
}
