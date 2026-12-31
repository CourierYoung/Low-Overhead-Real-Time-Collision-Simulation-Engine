#include <surface/host.hpp>
#include "rig.hpp"

namespace surface {

HostAlignment alignHost(HostAccess access, Modules settings, const Frame& frame,
        const Pose& target, const Pose& probe, AlignmentRequest request,
        WritePose write, void* context, std::span<const U> orderedRing) {
    if (!access.readPositions) return {HostState::MissingPositions};
    auto suggestion = !orderedRing.empty()
        ? suggestContourAlignment(settings, frame, target, probe, request, orderedRing)
        : suggestAlignment(settings, frame, target, probe, request);
    if (suggestion.status != AlignmentStatus::Suggested) return {HostState::Inactive, suggestion};
    if (!access.writePose) return {HostState::ReadOnly, suggestion};
    if (!write) return {HostState::MissingWriter, suggestion};
    return {write(context, suggestion) ? HostState::Accepted : HostState::Rejected, suggestion};
}

HostStep stepHost(Simulation& simulation, HostAccess access, Modules settings, Frame frame,
                  std::span<const Pose> poses, Submit write, void* context, InspectContacts inspect) {
    auto skip = [&](HostState reason) {
        simulation.reset();
        return HostStep{reason};
    };
    if (!access.readPositions) return skip(HostState::MissingPositions);
    for (const auto& p : poses) {
        if (!p.shape || p.positions.size() != p.shape->attr.size())
            return skip(HostState::MissingPositions);
        if ((!p.normals.empty() && p.normals.size() != p.positions.size()) ||
            (!p.shape->contact.empty() && (!access.readNormals || p.normals.empty())))
            return skip(HostState::MissingNormals);
    }
    if (access.writeOffsets && !write) return skip(HostState::MissingWriter);
    if (!access.writeOffsets) settings.disable(Module::SoftBody);

    struct Sink {
        Submit write;
        InspectContacts inspect;
        void* context;
        static bool receive(void* self, std::span<const Result> results) {
            auto& sink = *static_cast<Sink*>(self);
            if (sink.inspect) sink.inspect(sink.context, results);
            return !sink.write || sink.write(sink.context, results);
        }
    } sink{access.writeOffsets ? write : nullptr, inspect, context};
    auto info = simulation.stepWith(settings, frame, poses, Sink::receive, &sink);
    const auto state = !access.writeOffsets ? HostState::ReadOnly :
                       info.accepted ? HostState::Accepted : HostState::Rejected;
    return {state, info, settings.resolved(), true};
}

} // namespace surface
